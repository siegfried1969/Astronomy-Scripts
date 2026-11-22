import os
import glob
from astropy.io import fits

def read_fits_files(directory):
        # Remove surrounding quotes if present
    directory = directory.strip('"')
    directory = os.path.normpath(directory)

    fits_files = glob.glob(os.path.join(directory, "*_?????_WCS.fits"))
    fits_files.sort()  # Sort files for consistent ordering

    crota2_values = []

    if not fits_files:
        print("Error: No matching FITS files found in the directory.")
        return

    for fits_file in fits_files:
        try:
            with fits.open(fits_file) as hdul:
                crota2 = hdul[0].header['CROTA2']
                crota2_values.append(crota2)
        except Exception as e:
            print(f"Error reading the first FITS file: {e}")

    print(*crota2_values, sep="\n")   
    print(f"{sum(crota2_values) / len(crota2_values):.2f}")     


if __name__ == "__main__":
    directory = input("Enter the directory path containing FITS files: ").strip()
    read_fits_files(directory)
