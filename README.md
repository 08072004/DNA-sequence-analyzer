# DNA Sequence Analysis & Mutation Detection Tool

A Python-based application for analyzing DNA sequences and detecting mutations, featuring a user-friendly graphical interface.

## Features

### Single Sequence Analysis
- Sequence validation (A, T, C, G only)
- Basic statistics (length, nucleotide counts, GC%)
- Reverse-complement generation
- ORF detection and analysis
- DNA to protein translation

### Sequence Comparison
- Mutation detection (substitutions, insertions, deletions)
- Mutation classification
- Protein sequence comparison
- Impact analysis of mutations

### Visualization
- Sequence alignment view
- Mutation highlighting
- Protein sequence comparison

## Requirements

- Python 3.8+
- Required packages (see `requirements.txt`)

## Installation

1. Clone this repository:
   ```bash
   git clone <repository-url>
   cd dna-analyzer
   ```

2. Create and activate a virtual environment (recommended):
   ```bash
   python -m venv venv
   source venv/bin/activate  # On Windows: .\\venv\\Scripts\\activate
   ```

3. Install the required packages:
   ```bash
   pip install -r requirements.txt
   ```

## Usage

Run the application:
```bash
python app.py
```

### Single Sequence Analysis
1. Paste a DNA sequence in FASTA format or load from a file
2. Click "Analyze Sequence" to view the results
3. Explore the different tabs for detailed analysis

### Sequence Comparison
1. Enter or load two DNA sequences (reference and query)
2. Click "Compare Sequences" to analyze differences
3. View the mutation report and protein sequence comparison

## Example FASTA Files

Example FASTA files are provided in the `examples/` directory for testing.

## Project Structure

- `app.py`: Main application file
- `requirements.txt`: Python dependencies
- `examples/`: Example FASTA files for testing

## License

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.
