#!/usr/bin/env python3
"""
Simple program to find the constellation for given celestial coordinates.

Input format: HHMMSS.ss+DDMMSS.s (e.g. 092118.79-031225.4)
Output format: <coordinate_string> ; <constellation_name>

Requirements:
    pip install astropy
"""

import sys
from pathlib import Path
from astropy.coordinates import SkyCoord
import astropy.units as u

def parse_coordinate(coord_str):
    """Convert coordinate string to RA and Dec in decimal degrees."""
    # Split into RA and Dec parts
    if '+' in coord_str:
        ra_part, dec_part = coord_str.split('+')
        dec_sign = 1
    elif '-' in coord_str:
        ra_part, dec_part = coord_str.split('-')
        dec_sign = -1
    else:
        return None  # Invalid format

    # Parse RA (HHMMSS.ss)
    try:
        ra_h = int(ra_part[0:2])
        ra_m = int(ra_part[2:4])
        ra_s = float(ra_part[4:])
        ra_deg = (ra_h + ra_m/60 + ra_s/3600) * 15  # Convert to degrees
    except:
        return None

    # Parse Dec (DDMMSS.s)
    try:
        dec_d = int(dec_part[0:2])
        dec_m = int(dec_part[2:4])
        dec_s = float(dec_part[4:])
        dec_deg = dec_sign * (dec_d + dec_m/60 + dec_s/3600)
    except:
        return None

    # Validate ranges
    if not (0 <= ra_deg < 360 and -90 <= dec_deg <= 90):
        return None

    return ra_deg, dec_deg

def get_constellation(ra_deg, dec_deg, use_abbr=False):
    """Get constellation name for given RA and Dec in degrees."""
    coord = SkyCoord(ra=ra_deg*u.degree, dec=dec_deg*u.degree)
    constellation = coord.get_constellation()
    return constellation[:3] if use_abbr else constellation

def get_input_file():
    """Prompt user for input file path until valid file is provided or user exits."""
    while True:
        try:
            file_path = input("Enter the path to your coordinates file (or 'exit' to quit): ").strip()
            if file_path.lower() == 'exit':
                print("Exiting...")
                sys.exit(0)
            path = Path(file_path).expanduser()
            if path.exists() and path.is_file():
                return path
            print("Error: File not found. Please try again.")
        except (KeyboardInterrupt, EOFError):
            print("\nExiting...")
            sys.exit(0)

def process_file(input_path, output_path=None, use_abbr=False):
    """Process a file of coordinates and add constellation names."""
    if output_path is None:
        output_path = input_path.with_name(f"{input_path.stem}_out.txt")

    try:
        with open(input_path, 'r') as f:
            lines = [line.strip() for line in f if line.strip()]
    except Exception as e:
        print(f"Error reading file: {e}")
        return

    results = []
    for line in lines:
        parsed = parse_coordinate(line)
        if parsed:
            ra, dec = parsed
            constellation = get_constellation(ra, dec, use_abbr)
            results.append(f"{line} ; {constellation}")
        else:
            results.append(f"{line} ; INVALID")

    try:
        with open(output_path, 'w') as f:
            f.write('\n'.join(results))
        print(f"Success! Processed {len(lines)} coordinates. Results saved to: {output_path}")
    except Exception as e:
        print(f"Error writing output file: {e}")

def main():
    print("Constellation Finder")
    print("-------------------")

    # Get input file
    if len(sys.argv) > 1:
        input_path = Path(sys.argv[1])
        if not input_path.exists():
            print(f"File not found: {input_path}")
            input_path = get_input_file()
    else:
        input_path = get_input_file()

    # Check for output file and abbreviation flag
    output_path = Path(sys.argv[2]) if len(sys.argv) > 2 else None
    use_abbr = '--abbr' in sys.argv

    process_file(input_path, output_path, use_abbr)

if __name__ == "__main__":
    main()