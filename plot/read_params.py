#-------------------------------------------------------------------------------------
# Function to read the input file
# Returns a dictionary with the parameters
#-------------------------------------------------------------------------------------
def read_input_parameters(file_path):

    params = {}

    try:
        with open(file_path, "r") as file:
            for line in file:
                # Remove leading and trailing whitespace
                line = line.strip()

                # Ignore empty lines and comments
                if not line or line.startswith("#") or line.startswith(";"):
                    continue

                # Separate key and value
                if "=" in line:
                    key, value = line.split("=", 1)
                    key = key.strip()
                    value = value.strip()

                    # Convert value to appropriate type
                    try:
                        if "." in value:
                            params[key] = float(value)
                        else:
                            params[key] = int(value)
                    except ValueError:
                        params[key] = value

    except FileNotFoundError:
        print("Error : The file {file_path} is not found.")
    except Exception as e:
        print("Error while reading the file : {e}")

    return params
#-------------------------------------------------------------------------------------
