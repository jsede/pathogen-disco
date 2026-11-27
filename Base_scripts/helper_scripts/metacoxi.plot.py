import pandas as pd
import matplotlib.pyplot as plt
import argparse

# Parse command-line arguments
parser = argparse.ArgumentParser(description="Generate a taxonomic composition circle plot from a TSV file.")
parser.add_argument("input_file", help="Path to the input TSV file containing species and abundances.")
args = parser.parse_args()

# Load the input file
data = pd.read_csv(args.input_file, sep="\t", header=None, names=["Species", "Abundance"])

# Extract the base file name (without path or extension) for display
input_file_name = args.input_file.rsplit("/", 1)[-1]  # Remove path
input_file_name = input_file_name.rsplit(".", 1)[0]  # Remove extension

# Create the pie chart
plt.figure(figsize=(8, 8))
wedges, texts, autotexts = plt.pie(
    data["Abundance"], 
    labels=data["Species"], 
    autopct='%1.1f%%', 
    startangle=140
)

# Add the main title and subtitle
plt.suptitle("Taxonomic Composition - COXI gene", fontsize=14, y=0.95)  # Main title
plt.title(f"Source: {input_file_name}", fontsize=10, y=-0.05)  # Subtitle

# Save the plot in vector format (e.g., SVG and PDF)
output_filename = args.input_file.rsplit(".", 1)[0]  # Use input filename without extension
plt.savefig(f"{output_filename}.plot.pdf", format="pdf")  # PDF format

