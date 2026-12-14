from dja_cutouts import get_dja_cutouts

hdul = get_dja_cutouts(ra=34.4048289, dec=-5.22487, size_arcsec=4.0,
                       bands="all", output_path="cutouts/my_galaxy_dja.fits")

