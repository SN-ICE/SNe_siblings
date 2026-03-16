import numpy as np
import sys
from astropy import units as u
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.stats import sigma_clipped_stats
from astroquery.vizier import Vizier
from astroquery.skyview import SkyView
from photutils.detection import DAOStarFinder
import matplotlib.pyplot as plt
Vizier.ROW_LIMIT = -1

if len(sys.argv) < 2:
    raise Exception("Usage: python script.py <FITS_FILENAME>")
FILE = sys.argv[1]

# --------- parameters ---------------
FILENAME = FILE+'.fits'
NEW_FILENAME = 'finalimages/'+FILE+'.fits'
with fits.open(FILENAME) as hdul:
    hdr = hdul[0].header
    RA = float(hdr["RA"])
    DEC = float(hdr["DEC"])
    if "EPOCH" in hdr:
        YEAR_OF_OBSERVATION = float(hdr["EPOCH"])
    else:
        YEAR_OF_OBSERVATION = 2000.0   # fallback   
RADIUS = 0.050 #for NOT  0.275 #for O2K in deg
CATALOG_MAGNITUDE_LIMIT = 18.0
FWHM = 4 # pixels
IMAGE_MAGNITUDE_LIMIT = 1.0 # arbitrary
FONT_SIZE = 16

# --------- get catalog ----------------
catalog = type('catalog', (object,), dict()) # catalog container
coordinates = SkyCoord(ra=RA * u.deg, dec=DEC * u.deg, frame='icrs')
nomad = Vizier.query_region(coordinates, width=2*RADIUS * u.deg, catalog='NOMAD')['I/297/out']
i = [i for i, row in enumerate(nomad) if np.isfinite(row['Rmag']) and row['Rmag'] <= CATALOG_MAGNITUDE_LIMIT]
if len(i) < 3: raise Exception('Too few sources in catalog, try relax CATALOG_MAGNITUDE_LIMIT')
catalog.ra, catalog.dec, catalog.mag = map(np.array, [nomad['RAJ2000'][i], nomad['DEJ2000'][i], nomad['Rmag'][i]])
catalog.pm_ra, catalog.pm_dec = map(np.array, [nomad['pmRA'][i], nomad['pmDE'][i]])
catalog.ra = np.insert(catalog.ra, 0, RA)
catalog.dec = np.insert(catalog.dec, 0, DEC)
catalog.mag = np.insert(catalog.mag, 0, 10)
catalog.pm_ra = np.insert(catalog.pm_ra, 0, 0)
catalog.pm_dec = np.insert(catalog.pm_dec, 0, 0)

# catalog image and image coordinates
with SkyView.get_images(position=coordinates, survey='DSS', radius=RADIUS * u.deg)[0] as hdul:
    catalog.image = hdul[0].data
    catalog.wcs = WCS(hdul[0].header)
catalog.x, catalog.y = zip(*catalog.wcs.wcs_world2pix(list(zip(*(catalog.ra, catalog.dec))), 1))

image = type('image', (object,), dict()) # image container

# --------- load image ----------------
with fits.open(FILENAME) as hdul:
    image.image = hdul[0].data
    image.wcs = WCS(naxis=2)
image.wcs.wcs.ctype = ["RA---TAN", "DEC--TAN"]
image.wcs.wcs.crval = [RA, DEC]
image.wcs.wcs.crpix = np.array(image.image.shape[::-1]) / 2

# detect sources in the image
mean, median, std = sigma_clipped_stats(image.image, sigma=100)
sources = DAOStarFinder(fwhm=FWHM, threshold=5.*std)(image.image - median)
i = [i for i, row in enumerate(sources) if np.isfinite(row['mag']) and row['mag'] <= IMAGE_MAGNITUDE_LIMIT]
if len(i) < 3: raise Exception('Too few sources in image, try relax IMAGE_MAGNTIUDE_LIMIT')
image.x, image.y, image.mag = sources['xcentroid'][i], sources['ycentroid'][i], sources['mag'][i]                

# --------- interactive selection ----------
fig = plt.figure(figsize=(20,10))
ax = fig.add_subplot(121), fig.add_subplot(122)

clim = np.nanpercentile(catalog.image, (0.5, 99.75))
ax[0].imshow(catalog.image, origin='lower', cmap='gray_r', clim=clim)
ax[0].scatter(catalog.x, catalog.y, FWHM**2, edgecolors='red', lw=1.5)
for i, (x, y) in enumerate(zip(catalog.x, catalog.y)):
    ax[0].text(x, y, str(i), color='brown', fontsize=FONT_SIZE)
ax[0].set_title("Catalog", fontsize=FONT_SIZE)
ax[0].grid(ls='dotted', color='black')

clim = np.nanpercentile(image.image, (10.5, 97.75))
ax[1].imshow(image.image, cmap='gray_r', clim=clim, origin='lower')
ax[1].scatter(image.x, image.y, FWHM**2, edgecolors='red', lw=1.5)
for i, (x, y) in enumerate(zip(image.x, image.y)):
    ax[1].text(x, y, str(i), color='brown', fontsize=FONT_SIZE)
ax[1].set_title("Image", fontsize=FONT_SIZE)

plt.suptitle("Click at least 3 corresponding sources: left=Catalog, right=Image", fontsize=FONT_SIZE)
plt.tight_layout()
plt.show(block=False)

print("Click on catalog sources (left panel), press Enter when done")
cat_points = plt.ginput(n=-1, timeout=0)
cat_indices = [np.argmin((np.array(catalog.x)-x)**2 + (np.array(catalog.y)-y)**2) for x, y in cat_points]

print("Click on image sources (right panel), press Enter when done")
img_points = plt.ginput(n=-1, timeout=0)
img_indices = [np.argmin((np.array(image.x)-x)**2 + (np.array(image.y)-y)**2) for x, y in img_points]

plt.close(fig)

if len(cat_indices) < 3 or len(img_indices) < 3 or len(cat_indices) != len(img_indices):
    raise Exception("Need at least 3 matching sources and same number of selections in both panels")

mapping = dict(zip(cat_indices, img_indices))

# --------- WCS solution ----------
catalog.i, image.i = np.transpose(list(mapping.items()))
solution = type('solution', (object,), dict()) # solution container
solution.image, solution.x, solution.y = image.image, image.x[image.i], image.y[image.i]
solution.ra, solution.dec, solution.mag = catalog.ra[catalog.i], catalog.dec[catalog.i], catalog.mag[catalog.i]
solution.pm_ra, solution.pm_dec = catalog.pm_ra[catalog.i], catalog.pm_dec[catalog.i]

# proper motion correction
dt = YEAR_OF_OBSERVATION - 2000
solution.ra = (solution.ra * u.deg + dt * solution.pm_ra * u.marcsec).value
solution.dec = (solution.dec * u.deg + dt * solution.pm_dec * u.marcsec).value

# naive image coordinates from catalog sky coordinates using dummy wcs
x, y = map(np.array, zip(*image.wcs.wcs_world2pix(list(zip(*(solution.ra, solution.dec))), 1)))

# calculate transformation matrix
A = np.vstack((solution.x - solution.x.mean(), solution.y - solution.y.mean())).T
b = x - x.mean(), y - y.mean()
CD = np.linalg.lstsq(A, b[0], rcond=None)[0], np.linalg.lstsq(A, b[1], rcond=None)[0]

# create wcs solution
solution.wcs = WCS(naxis=2)
solution.wcs.wcs.ctype = ['RA---TAN', 'DEC--TAN']
solution.wcs.wcs.crval = [solution.ra.mean(), solution.dec.mean()] # ra, dec reference point
solution.wcs.wcs.crpix = [solution.x.mean(), solution.y.mean()] # x, y reference point
solution.wcs.wcs.cd = CD

# catalog sky coordinates to image coordinates using wcs solution
solution.x, solution.y = zip(*solution.wcs.wcs_world2pix(list(zip(*(solution.ra, solution.dec))), 1))

# --------- show final WCS solution ----------
fig = plt.figure(figsize=(20,10))
ax = fig.add_subplot(111, projection=solution.wcs)
clim = np.nanpercentile(solution.image, (0.5, 99.5))
ax.imshow(solution.image, cmap='gray_r', clim=clim)
ax.scatter(solution.x, solution.y, FWHM**2, edgecolors='red', lw=1.5)
ax.grid(ls='dotted', color='black')
plt.title("Final Image with WCS Solution", fontsize=FONT_SIZE)
plt.show()

# --------- save image ----------
with fits.open(FILENAME) as hdul:
    hdul[0].header.update(solution.wcs.to_header())
    hdul.writeto(NEW_FILENAME)
