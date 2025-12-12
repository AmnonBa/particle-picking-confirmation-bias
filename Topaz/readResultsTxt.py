
from readMrcFile import readMrcFile

def readResultsTxt(file_path):
    xIndicies = []
    yIndicies = []
    scores = []

    try:
        with open(file_path, 'r') as file:
            for line_number, line in enumerate(file, 1):
                # Strip whitespace from the beginning and end of the line
                line = line.strip()

                # Skip empty lines
                if not line:
                    continue

                # Split the line into tokens
                tokens = line.split('\t')

                if line_number >= 2 and float(tokens[3]) > 1:
                    xIndicies.append(tokens[1])
                    yIndicies.append(tokens[2])
                    scores.append(tokens[3])
                if line_number >= 2 and float(tokens[3]) < 1:
                    break

        return xIndicies, yIndicies, scores
    except FileNotFoundError:
        print(f"Error: The file '{file_path}' was not found.")
    except IOError:
        print(f"Error: There was an issue reading the file '{file_path}'.")


# Example usage
#file_path = 'data/EMPIAR-10025/topaz/predicted_particles_all_upsampled.txt'  # Replace with your file path
#xIndicies, yIndicies, scores = readResultsTxt(file_path)

