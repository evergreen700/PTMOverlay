# PTMOverlay
Capstone PTM alignment
This pipeline has been successfully tested on Linux, Windows and Mac (Intel and Apple Silicon) systems. On Apple Silicon Macs, see [MUSCLE Executable](#muscle-executable) for one extra setup step.

## UV Environment (Recommended)
To set up the workflow, first clone the git repository:
```
git clone https://github.com/evergreen700/PTMOverlay
cd PTMOverlay
```
If UV is not installed:
```
pip install uv
```
Create the UV environment:
```
uv sync
```
Install the non-Python tools (`pdf2svg` is needed for `snakemake figures`; `gcc@11` provides the runtime libraries for the bundled Apple Silicon MUSCLE binary):
```
brew install pdf2svg gcc@11 (Mac)
sudo apt-get install pdf2svg (Linux)
```
Run the workflow:
```
uv run snakemake --cores all
```
The final output files will be in the folder `align_reports`

## Native

There are extensive packages to install, so a conda environment is recommended. Instructions for creating a new conda environment can be found here: https://docs.conda.io/projects/conda/en/latest/user-guide/tasks/manage-environments.html

Install dependencies using pip:
```
pip install matplotlib pandas numpy pyyaml requests pyteomics biopython beautifulsoup4 lxml snakemake ncbi-taxonomist svgutils six openpyxl
brew install pdf2svg gcc@11 (Mac)
sudo apt-get install pdf2svg (Linux)
```
Clone the git repository:
```
git clone https://github.com/evergreen700/PTMOverlay
```

We have not extensively tested all the packages this tool requires. These are the versions we have used:
- pyteomics: 4.7.5
- biopython: 1.85
- lxml: 5.3.1
- snakemake: 9.1.1
- ncbi-taxonomist: 1.2.1

### MUSCLE Executable
The workflow uses MUSCLE v5 (`-align`/`-output` syntax). `scripts/runMUSCLE.py` picks the executable automatically:
1. If a MUSCLE v5 is on your `PATH` (e.g. `conda install -c bioconda muscle`), it is used.
2. Otherwise, the bundled MUSCLE 5.3 executable in `executables/` that matches your OS and CPU is used (Windows, Linux x86_64/aarch64, macOS Intel/Apple Silicon).

On Apple Silicon Macs, the bundled executable needs Homebrew's GCC 11 runtime libraries:
```
brew install gcc@11
```
Without them, MUSCLE jobs fail with `Library not loaded: /opt/homebrew/opt/gcc@11/...`.

If no executable works on your system, download MUSCLE v5 from https://github.com/rcedgar/muscle/releases and either put it on your `PATH` as `muscle` or replace the matching file in `executables/`.

### Execution
To run the workflow, place proteomes and kegg annotation files in the folder designated as `proteome_dir` in the config file. Place .pepXML files in folders sorted by ptm type within the folder designated as `pepXML_dir` in the config file. Below is an example of the file structure:
```
PTMOverlay
+ proteome
| + GCA_002847685.2.faa
| + GCA_002847685.2.kegg.txt
| + ...
+ mass_spec
| + Phospho
| | + BioD_urine_UMB0005_01_12Apr24_Arwen_WBEH-23-02-03.pepXML
| | + ... (other phospho pepXMLs)
| + ... (other PTM types)
+ index_umb_taxa_gca.tsv
+ PTM_BestLocalization_AllStrains_20260828.xlsx
+ README.md
+ snakefile
+ ...
```

`index_umb_taxa_gca.tsv` is a tab-separated file that is used to match between mass spec strain IDs (UMB####), species name, and proteome assembly (GCA). If you are using your own mass spec and proteome files, make sure that the names are in this tsv.

`PTM_BestLocalization_AllStrains_20260828.xlsx` is an Excel spreadsheet with the localization scores and information for each PTM location. The code assumes that the spreadsheet has 3 tabs labeled: Acetyl_Carbamyl, Methylation, and Phosphorylation. The columns that are needed for the workflow are `Strain`, `PTM`, `Site_Probabilities`, and `Protein`. If you are using your own localization scores from the mass spectrometry data, you can change the `localization_info` file path in the `config.yaml` file to your local file.

To run the workflow on your operating system:
```
cd PTMOverlay
snakemake --cores all
```

## Example run
The kegg annotation files are included as an example. The proteomes and the mass spec search results
are downloaded automatically from the MassIVE ftp server (see `ftp_credentials.yaml`) when running
snakemake: `download_sequence_ftp` fetches one `.fasta` per assembly into `proteome/`, and
`download_mass_spec_ftp` fetches one directory per search into `mass_spec/`, unpacking the `.pepXML`
files out of the downloaded zip archives. Until the data is public, edit the `ftp_credentials.yaml` file with your username and password to access the data before running the workflow. Budget ~10 GB of free disk for the unpacked mass spec data.
We recommend keeping the config file the way it is for the first run. If there are other orthologs or pathways you want to look at on the 31 species, rerunning with modified parameters will run faster if intermediates are already generated.
