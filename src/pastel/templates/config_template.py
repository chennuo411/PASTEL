"Configuration file for PASTEL"

# =========================================================
# User-defined CATALOG location
# =========================================================
# The catalog must contain:
#   id, redshift, ra, dec, (X, Y)
# Recommended columns:
#   project  : JADES / PRIMER / COSMOSWEB / BEACON / other project name
#   tile     : required for COSMOSWEB / BEACON if object-level tile is needed
catname = ''


# =========================================================
# User-defined working folder
# =========================================================
# IMPORTANT:
# This is where ALL PASTEL output folders/files will be stored.
homedir = ''

# =========================================================
# Where the imaging data are saved
# =========================================================
imagedir = ''


# =========================================================
# User-defined filters
# =========================================================
user_filternum = []

# All possible NIRCam filters (Broad + Medium band):
# ['F070W','F090W','F115W','F140M','F150W', 'F162M', 'F182M','F200W','F210M', 
#  'F250M', 'F277W', 'F300M', 'F335M','F356W','F360M','F410M','F430M','F444W', 'F460M','F480M']
# HST filters (ACS ancillary): 
# ['F435W', 'F606W', 'F814W']

# =========================================================
# RGB filters
# =========================================================
# convention: [blue, green, red]
rgbfilter = ['F090W', 'F200W', 'F356W']

# =========================================================
# Pixel scale and cutout size
# =========================================================
pixel_scale =
# arcsec / pixel
# JADES: 0.03
# PRIMER: 0.04
# COSMOS-Web: 0.03 or 0.06
# BEACON: 0.0315
#
# Requirement:
# All input images for one run should have the same pixel_scale.
# Please bin/resample the images yourself before running PASTEL.

# =========================================================
# Pixel selection criteria
# =========================================================
sn_thresh =
min_pix   =


# =========================================================
# SFH mode setting
# =========================================================
sfh_mode = ''
# Options:
#   'CSFH'
#   'delayed'


# =========================================================
# Project name / field name
# =========================================================
# Recommended:
# Put project/tile information in the catalog columns: with the column name of project, field/tile
#
# If not in catalog, set here manually.
projectname = []
# Example:
#   ['JADES', 'CDFS']
#   ['PRIMER', 'uds']
#   ['PRIMER', 'cosmos']
#   ['COSMOSWEB', 'cosmos']
#   ['BEACON', '1420+5253']
#   ['UNCOVER', 'abell2744']


