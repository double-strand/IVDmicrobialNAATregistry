# IVD microbial NAAT registry  
Workflow dedicated to mapping FDA-Cleared / Approved IVDs Nucleic Acid Amplification Tests (NAATs) to pathogen taxonomic names. 

## Installation & Setup

### 1. System Prerequisites
* **R** ($\ge$ 4.4.0 recommended)
* **System C/C++ libraries** (required on Linux/macOS to compile `pdftools` and `xml2`):
  * **Ubuntu / Debian:**
    ```bash
    sudo apt-get update && sudo apt-get install -y libpoppler-cpp-dev libxml2-dev libcurl4-openssl-dev libssl-dev
    ```
  * **macOS (Homebrew):**
    ```bash
    brew install poppler libxml2
    ```
  * **Windows:** Pre-compiled CRAN binaries include all required libraries out of the box.

### 2. Clone the Repository
```bash
git clone [https://github.com/double-strand/ampRegistry.git](https://github.com/double-strand/ampRegistry.git)
cd ampRegistry
```

### 3. Install Required R Packages
Launch R (or open `ampRegistry.Rproj` in RStudio) and install the CRAN dependencies:

```r
install.packages(c(
  "tidyverse",  # dplyr, tidyr, stringr, purrr, readr, tibble
  "rvest",      # HTML scraping of FDA IVD microbial registry
  "xml2",       # DOM parsing
  "httr",       # HTTP requests & FDA Decision Summary PDF retrieval
  "pdftools",   # PDF text extraction
  "ellmer",     # Structured LLM classification & NER (Google Gemini)
  "jsonlite",   # JSON serialization
  "cachem",     # Local disk caching of PDF & LLM checkpoints
  "rentrez"     # NCBI E-utilities Taxonomy queries
))
```

### 4. Configure API Keys (`.Renviron`)
Live execution of the LLM classification/NER steps and high-throughput NCBI Taxonomy lookups uses two API keys stored as environment variables. Create or edit `~/.Renviron` (or run `usethis::edit_r_environ()` in R):

```ini
GEMINI_API_KEY="your_google_ai_studio_api_key"
ENTREZ_KEY="your_ncbi_entrez_api_key"
```
Restart your R session after saving `.Renviron`.
* **`GEMINI_API_KEY` *(Required for live runs of Steps 3 & 8)*:** Authenticates `ellmer` with the Google Gemini API (`temperature = 0`) for NAAT technology gating and 510(k) Decision Summary Named Entity Recognition (NER).
* **`ENTREZ_KEY` *(Recommended for Steps 6–9)*:** Raises the NCBI E-utilities rate limit from 3 requests/sec to 10 requests/sec to avoid HTTP `429` throttling during batch taxonomic resolution.

### 5. Network Access Requirements
Running the live scraping and resolution pipeline requires outbound HTTPS (`port 443`) access to:
* `www.fda.gov` — FDA *Nucleic Acid Based Tests* microbial IVD table (Step 1)
* `www.accessdata.fda.gov` — CDRH 510(k) / De Novo Decision Summary PDFs (Steps 3 & 8)
* `eutils.ncbi.nlm.nih.gov` — NCBI Taxonomy E-utilities API (`esearch`, `esummary`, `efetch`) (Steps 6–9)
* `generativelanguage.googleapis.com` — Google Gemini API endpoint (Steps 3 & 8)

---

## Usage

### Option A: Run the Full Pipeline
Execute `FDA510kpathogens.




**Building that mapping required synthesizing three distinct layers of knowledge: (i) clinical diagnostics; (ii) pathogen nomenclature, and (iii) bioinformatic search patterns**.  
**The objective was to bridge the gap between "FDA regulatory labels" and approved organism taxonomic names.**   
The map was built using the following data normalization steps applied for creating the pathogen_synonyms map, i.e. transforming "Human-Readable Clinical Text" into "Machine-Readable Biological Identifiers."    
**1. Correcting "Double-i" and Spelling Artifacts**    
Many older scientific or medical texts use variations of Latin endings.  
Example: Candida kruseii vs. Candida krusei.  
Logic: The International Code of Nomenclature for algae, fungi, and plants (ICN) standardized many of these names. Most sequence databases (NCBI) use the single "i" version. The script identifies the “typos” and mapped the entries to the current taxonomic standard.  
**2. Resolving Clinical Shorthand**  
Medical professionals and the FDA often use acronyms that don't exist in a genome database.  
Example: Strep A, GBS, CT/GC.  
Logic:  
Strep A (Group A Streptococcus) is almost exclusively Streptococcus pyogenes.  
GBS (Group B Streptococcus) is Streptococcus agalactiae.    
CT/GC are standard clinical abbreviations for Chlamydia trachomatis and Neisseria gonorrhoeae.    
These acronyms were mapped by identifying the "Indications for Use" typically associated with those abbreviations in FDA 510(k) summaries.   
**3. Mapping Product-to-Host (Functional Mapping)**  
Some FDA entries describe the target of the test rather than the organism itself.    
Example: Shiga Toxin.   
Logic: Shiga toxin is a protein produced primarily by STEC (Shiga toxin-producing Escherichia coli) and Shigella dysenteriae. To run an inclusivity check, a primer to a toxin name must be aligned to the genes (stx1 or stx2) within the host genome. Genes mapped this to E. coli as the most common primary diagnostic target.    
**4. Handling Taxonomic "Collapse"**   
The FDA often approves tests for a whole genus or "group," while bioinformatics requires a specific sequence.   
Example: Leishmania species or Mycobacterium species.    
Logic: the "species" or "group" suffix is stripped. In NCBI, searching for the Genus name (Leishmania) is the correct way to retrieve all relevant species for an inclusivity audit.    

## Data source:  
The FDA https://www.fda.gov/medical-devices/in-vitro-diagnostics/nucleic-acid-based-tests#microbial which reports approved NAATs applied to detect pathogens.  
The data features 4 attributes: Microorganism, Trade Name, Manufacturer and a Submission ID.    
## Workflow:  
###   Step 1  - Ingest FDA IVD microbial table → microbial_df  
###   Step 2  - Build organism_mapping (unique label × Submission ID)  
###   Step 3  - Fetch PDF summary for every unique Submission ID  
 - Run LLM technology classifier → submission_tech_df    
 - Filter: select NAAT (amplification-based) submissions only → naat_submissions  
###   Step 4  - Filter microbial_df and organism_mapping to naat_submissions  
###   Step 5  - Split labels into "binomial/uninomial" candidates (Subset 1) vs. noisy /multi-agent / panel labels (Subset 2). 
###   Step 6  - Resolve Subset 1 labels to a unique NCBI Taxonomy ID -> pathogen_set1.  
###   Step 7  - Expand Subset 2 multi-agent labels (e.g. "CT/GC"), apply acronym expansion, and resolve to NCBI Taxonomy IDs -> pathogen_set2.   
###   Step 8  - For 510(k) submissions still unmapped, fetch the FDA summary PDF and use an LLM (NER) to extract organism names -> pathogen_set3.  
###   Step 9  - Merge all three sets, dedupe by TaxID, and attach taxonomic metadata (rank, division, genus, species, ...) from NCBI -> FDA510kPathogens.  
<hr />  
<img src="assets/workflowDiagram.png" width="1200" alt="workflowDiagram">
