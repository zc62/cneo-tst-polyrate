import sys
natom = 7
atom_symbols = ['H', 'C', 'H', 'H', 'H', 'O', 'H']  # Chemical symbols for 7 atoms

def extract_xyz_from_text(input_file, output_file):
    # Read the input text file
    with open(input_file, 'r') as f:
        lines = f.readlines()

    # Initialize lists for X, Y, and Z coordinates
    x_coords, y_coords, z_coords = [], [], []
    comments = []
    atom_count = 0
    reading_xyz = False

    # Extract X, Y, and Z values from each line
    for line in lines:
        if line.startswith(" s ="):
            reading_xyz = True
            # Retain the " s =" information in the comment line
            comments.append(line.strip())
            if atom_count == natom:
                # Write the previous geometry to the output file
                with open(output_file, 'a') as xyz_file:
                    xyz_file.write(f"{atom_count}\n{comments[-2]}\n")
                    for i, (x, y, z) in enumerate(zip(x_coords, y_coords, z_coords)):
                        xyz_file.write(f"{atom_symbols[i]:<2} {x*0.529177249:14.6e} {y*0.529177249:14.6e} {z*0.529177249:14.6e}\n")
                # Clear the coordinates for the next geometry
                x_coords, y_coords, z_coords = [], [], []
                atom_count = 0
        else:
            # Split the line into columns (assuming space-separated values)
            columns = line.split()
            if reading_xyz and len(columns) >= 4 and columns[0].isdigit():
                try:
                    x = float(columns[1])
                    y = float(columns[2])
                    z = float(columns[3])
                    x_coords.append(x)
                    y_coords.append(y)
                    z_coords.append(z)
                    atom_count += 1
                    if atom_count == natom:
                        reading_xyz = False
                except ValueError:
                    # Skip lines that don't contain valid numeric values
                    pass

    # Write the last geometry to the output file
    with open(output_file, 'a') as xyz_file:
        xyz_file.write(f"{atom_count}\n{comments[-1]}\n")
        for i, (x, y, z) in enumerate(zip(x_coords, y_coords, z_coords)):
            xyz_file.write(f"{atom_symbols[i]:<2} {x*0.529177249:14.6e} {y*0.529177249:14.6e} {z*0.529177249:14.6e}\n")

    print(f"XYZ file '{output_file}' created successfully!")

# Example usage
input_file = sys.argv[1] + "/ch4ohtr7.fu6"
output_file = sys.argv[2]
extract_xyz_from_text(input_file, output_file)
