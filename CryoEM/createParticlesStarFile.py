def duplicate_and_increment_last_line(input_file, output_file, num_duplicates=10000):
    # Open the input file and read all lines
    with open(input_file, 'r') as file:
        lines = file.readlines()

    if not lines:
        print("The file is empty.")
        return

    # Get the last line of the file
    last_line = lines[-1].rstrip('\n')

    # Split the line by spaces to find the part with the '000001@'
    line_parts = last_line.split()

    # Find the part containing '000001@'
    for i, part in enumerate(line_parts):
        if '@' in part and part.split('@')[0].isdigit():
            # Extract the numeric part and increment it for each duplicate
            original_number = int(part.split('@')[0])
            base_path = part.split('@')[1]
            break
    else:
        print("The required pattern was not found in the last line.")
        return

    # Write the original content plus the modified last line to the output file
    with open(output_file, 'w') as file:
        # Write the original lines
        file.writelines(lines)
        file.writelines('\n')

        # Append the incremented last line num_duplicates times
        for increment in range(1, num_duplicates-1):
            # Create a new incremented part (keeping the same length, padded with zeros)
            new_number = f'{original_number + increment:06d}@{base_path}'
            # Replace the old part in the line
            new_line = last_line.replace(f'{original_number:06d}@{base_path}', new_number)
            # Write the new line to the file
            file.write(new_line + '\n')

    print(f"Successfully duplicated and incremented the last line {num_duplicates} times in {output_file}")


# Example usage
input_file = 'particles.star'
output_file = 'particles_duplicate.star'
duplicate_and_increment_last_line(input_file, output_file, num_duplicates=400000)