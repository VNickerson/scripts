r"""
================================================================================
SCRIPT NAME: merge_transfac.py

WHAT THIS SCRIPT DOES:
    1. Scans a user-specified input directory for individual TRANSFAC files.
    2. Counts and prints how many individual TRANSFAC files were found.
    3. Merges all individual TRANSFAC files into a single TRANSFAC file,
       retaining all information from every individual file.
    4. Adds the generation date and time (YYYY-MM-DD_HH-MM-SS) to the end of
       the merged file name.
    5. Saves the merged file in the specified output (outsource) directory and
       prints out the total number of files merged.

USER INPUTS REQUIRED (TYPES & EXAMPLES):
    When you run this script, you will be asked for the following inputs:

    1. Input Directory Pathway (Type: String - Folder Path)
       - Description: Path to the folder containing your individual TRANSFAC files.
       - Examples:
           * MobaXterm / Linux : /home/username/data/transfac_files
           * Relative path     : ./transfac_input
           * Windows           : C:\Users\username\Documents\transfac_files

    2. Output / Outsource Directory Pathway (Type: String - Folder Path)
       - Description: Path to the folder where the merged TRANSFAC file will
         be saved. (If the folder does not exist yet, it will be created
         automatically.)
       - Examples:
           * MobaXterm / Linux : /home/username/data/merged_output
           * Relative path     : ./transfac_output
           * Windows           : C:\Users\username\Documents\merged_output

    3. TRANSFAC File Extension(s) (Type: String - Optional, Default: .transfac)
       - Description: The file extension used by your TRANSFAC files. Press
         Enter to use the default (.transfac), or enter one or more
         comma-separated extensions.
       - Examples:
           * Default           : .transfac
           * Other single type : .tf
           * Multiple types    : .transfac, .tf, .dat

    4. Merged File Base Name (Type: String - Optional, Default: merged_transfac)
       - Description: The base name for the output file before the date and time
         stamp is added to the end of the file name. Press Enter for default.
       - Examples:
           * Default input     : merged_transfac
             -> Output name    : merged_transfac_2026-12-15_11-30-45.transfac
           * Custom input      : liver_motifs
             -> Output name    : liver_motifs_2026-12-15_11-30-45.transfac
================================================================================
"""

from datetime import datetime
from pathlib import Path


def clean_path(raw_input: str) -> Path:
    """Strip surrounding quotes/spaces and expand '~' to the home directory."""
    cleaned = raw_input.strip().strip('"').strip("'")
    return Path(cleaned).expanduser()


def parse_extensions(raw_ext: str) -> tuple[str, ...]:
    """Convert user-entered extensions into a normalized tuple (e.g., ('.transfac',))."""
    if not raw_ext.strip():
        return (".transfac",)

    extensions = []
    for item in raw_ext.split(","):
        ext = item.strip().lower()
        if ext:
            if not ext.startswith("."):
                ext = f".{ext}"
            extensions.append(ext)

    return tuple(extensions) if extensions else (".transfac",)


def main() -> None:
    print("=== TRANSFAC File Counter & Merger ===")

    # 1. Gather user inputs
    raw_input_dir = input("Enter the input directory pathway: ")
    if not raw_input_dir.strip():
        print("Error: An input directory pathway is required.")
        return
    input_dir = clean_path(raw_input_dir)

    if not input_dir.is_dir():
        print(f"Error: Input directory does not exist -> {input_dir}")
        return

    raw_output_dir = input("Enter the output (outsource) directory pathway: ")
    if not raw_output_dir.strip():
        print("Error: An output directory pathway is required.")
        return
    output_dir = clean_path(raw_output_dir)

    raw_extensions = input(
        "Enter TRANSFAC file extension(s) [Press Enter for default '.transfac']: "
    )
    extensions = parse_extensions(raw_extensions)

    raw_base_name = input(
        "Enter base name for the merged file [Press Enter for 'merged_transfac']: "
    ).strip()
    base_name = raw_base_name if raw_base_name else "merged_transfac"

    # 2. Find and count individual TRANSFAC files in the input directory
    transfac_files = sorted(
        file_path
        for file_path in input_dir.iterdir()
        if file_path.is_file() and file_path.suffix.lower() in extensions
    )

    individual_count = len(transfac_files)
    print(f"\nNumber of individual TRANSFAC files found: {individual_count}")

    if individual_count == 0:
        print(
            f"No files ending in {', '.join(extensions)} were found in '{input_dir}'."
        )
        return

    # 3. Prepare output directory and timestamped output file name
    output_dir.mkdir(parents=True, exist_ok=True)
    timestamp = datetime.now().strftime("%Y-%m-%d_%H-%M-%S")
    output_ext = extensions[0]
    output_filename = f"{base_name}_{timestamp}{output_ext}"
    output_path = output_dir / output_filename

    # Exclude output_path just in case input_dir and output_dir are the same
    files_to_merge = [
        f for f in transfac_files if f.resolve() != output_path.resolve()
    ]

    # 4. Merge files in binary mode to retain 100% of original data/encoding
    merged_count = 0
    with open(output_path, "wb") as outfile:
        for file_path in files_to_merge:
            with open(file_path, "rb") as infile:
                content = infile.read()
                outfile.write(content)

                # Ensure the next file starts on a new line without altering data
                if content and not content.endswith(b"\n"):
                    outfile.write(b"\n")

            merged_count += 1

    # 5. Print final summary
    print(f"Merged TRANSFAC file saved to: {output_path}")
    print(f"Total number of files merged: {merged_count}")


if __name__ == "__main__":
    main()
