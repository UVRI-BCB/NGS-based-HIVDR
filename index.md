# NGS-Based HIV Drug Resistance Validation

## Overview

This project documents the validation of Next-Generation Sequencing (NGS) methods for HIV drug resistance (HIVDR) testing using the Illumina MiSeq platform. The validation compares consensus sequences generated from NGS data with traditional Sanger sequencing results to assess concordance and reliability.

## Workflow Summary

The validation workflow consists of three main stages:

1. **NGS Data Generation** - Illumina MiSeq sequencing
2. **Consensus Sequence Generation** - HyDRA web analysis
3. **Validation** - Pairwise comparison with Sanger sequences

---

## Methodology

### 2. Data Processing with HyDRA Web

#### Upload and Quality Control
1. Upload raw FASTQ files from MiSeq to [HyDRA web platform](https://hydra.canada.ca/)
2. Perform quality assessment of raw reads
   - Evaluate read quality metrics
   - Assess coverage distribution
   - Check for potential contamination

#### Consensus Sequence Generation
- **Mutation Detection Threshold**: 20%
- **Minimum Coverage**: [Specify minimum coverage requirement]
- **Reference Sequence**: [Specify HIV reference used, e.g., HXB2]

**Rationale for 20% Threshold**: The 20% detection threshold was selected to:
- Detect clinically relevant minority drug resistance mutations
- Balance sensitivity and specificity
- Align with established guidelines for HIVDR surveillance

#### Output Files
HyDRA generates:
- Consensus sequences (FASTA format)
- Mutation reports
- Coverage statistics
- Quality metrics

### 3. Validation Against Sanger Sequencing

#### Sanger Sequencing Protocol
- **Target Regions**: Protease (PR), Reverse Transcriptase (RT), and Integrase (INT)

#### Mutation-Based Comparison Approach

Rather than computing overall sequence identity, the validation focuses on **drug resistance mutation concordance**, which is more clinically relevant for HIVDR testing.

**Comparison Method**:
1. Extract drug resistance mutations from both HyDRA and Sanger reports
2. Categorize mutations by drug class and significance level:
   - **Protease**: PI Major, PI Accessory
   - **Reverse Transcriptase**: NRTI, NNRTI
   - **Integrase**: INSTI Major, INSTI Accessory
3. Compare mutation lists for each sample
4. Calculate concordance levels (Full, Partial, or None)
5. Generate summary statistics by mutation category

**Rationale**: 
- Drug resistance is determined by specific mutations, not overall sequence similarity
- Clinical interpretation depends on the presence/absence of known resistance mutations
- This approach directly assesses the reliability of HIVDR genotyping results

**Analysis Tools**:
- **HyDRA Output**: `sequenceSummaries.csv` files containing mutation calls
- **Data Processing**: R scripts for automated concordance calculation
- **Sample Matching**: Custom mapping files linking NGS and Sanger identifiers

**Metrics Evaluated**:
- Concordance rates by drug class (NRTI, NNRTI, PI, INSTI)
- Major vs. Accessory mutation concordance
- Region-specific performance (PR, RT, INT)
- Discordance pattern analysis

---

## Downstream Analysis

### Comparing NGS and Sanger Based on HIVDR Profiles from Stanford HIVdb

The downstream analysis compares drug resistance mutations detected by NGS (HyDRA at 20% threshold) with Sanger sequencing using automated concordance calculation. HyDRA web platform uses the Stanford HIVdb algorithm to interpret drug resistance mutations and generate resistance profiles for different drug classes.

#### Understanding the Data Structure

Both NGS (HyDRA) and Sanger sequencing outputs are processed through Stanford HIVdb, which categorizes mutations as:
- **Major mutations**: Primary resistance mutations with strong evidence for reduced drug susceptibility
- **Accessory mutations**: Secondary mutations that may contribute to resistance or compensate for fitness costs
- **Drug class-specific mutations**: NRTI, NNRTI (Reverse Transcriptase); PI (Protease); INSTI (Integrase)

The concordance analysis compares these mutation profiles between the two methods to validate NGS performance.

#### Analysis Workflow

**1. Data Import and Preparation**

HyDRA generates `sequenceSummaries.csv` files for each target region containing:
- Sequence identifiers
- Detected drug resistance mutations
- Mutation classifications (Major/Accessory for PI and INSTI; NRTI/NNRTI for RT)

**R Code for Initial Setup and Sample ID Mapping**:

```r
# Clear workspace and set working directory
rm(list = ls())
setwd("~/Desktop/MRC/ABL-Sanger/")

# Import sample ID to V-number mapping file
# This file links NGS sample identifiers to Sanger sequence identifiers
sample_vnos <- read.csv('~/Downloads/abl-sanger.csv')

# Filter for plasma samples only (exclude DBS or other sample types)
sample_vnos <- sample_vnos[sample_vnos$sampletype == 'PLASMA', ]

# Standardize V-numbers for consistent matching
sample_vnos$vnumber <- sub('i', '', sample_vnos$vnumber)      # Remove 'i' prefix
sample_vnos$vnumber <- gsub('-', '_', sample_vnos$vnumber)    # Replace dashes with underscores

# Extract simplified sample IDs
sample_vnos$sampleid2 <- sub('.*DTG-', '', sample_vnos$sampleid)

# Keep only unique sample ID mappings
sample_vnos <- sample_vnos[c(1, 5)]
sample_vnos <- sample_vnos[!duplicated(sample_vnos), ]
```

**Sample ID Standardization**:

The analysis requires careful sample ID standardization to match NGS and Sanger sequences:

```r
# Function to standardize HyDRA sample IDs
standardize_sample_id <- function(sequence_name) {
  # Remove HyDRA consensus suffix
  id <- sub('_Consensus_20%', '', sequence_name)
  
  # Remove study-specific prefixes
  id <- sub('DTG-', '', id)
  id <- sub('.*ADR-', '', id)
  
  # Standardize numbering format (pad with leading zero if needed)
  id <- gsub("-(\\d{3})$", "-0\\1", id)
  
  # Handle special cases
  id[grepl('2023-P-0257', id)] <- 'P-2023-0257'
  id[grepl('2023-P-0259', id)] <- 'P-2023-0259'
  
  return(id)
}
```

**2. Target Regions Analyzed**

Three HIV pol gene regions are processed independently:

| Region | File | Mutations Analyzed |
|--------|------|-------------------|
| **Integrase (INT)** | `sequenceSummaries.csv` | INSTI Major, INSTI Accessory |
| **Reverse Transcriptase (RT)** | `sequenceSummaries.csv` | NRTI, NNRTI |
| **Protease (PR)** | `sequenceSummaries.csv` | PI Major, PI Accessory |

**R Code for Integrase (INT) Data Processing**:

```r
# Define columns of interest for integrase mutations
int_cols <- c('Sequence.Name', 'INSTI.Major', 'INSTI.Accessory')

# Import HyDRA NGS data from multiple runs
abl_int1 <- read.csv('ABL/combined/ABL/reports-INT/sequenceSummaries.csv')
abl_int2 <- read.csv('ABL/combined/ABL/report-Run006-INT/sequenceSummaries.csv')
abl_int <- rbind(abl_int1, abl_int2)  # Combine runs

# Extract relevant columns
abl_int <- abl_int[int_cols]

# Standardize sample IDs
abl_int$Sequence.Name <- sub('_Consensus_20%', '', abl_int$Sequence.Name)
abl_int$SampleID <- sub('DTG-', '', abl_int$Sequence.Name)
abl_int$SampleID <- sub('.*ADR-', '', abl_int$SampleID)
abl_int$SampleID <- gsub("-(\\d{3})$", "-0\\1", abl_int$SampleID)
abl_int$SampleID[grepl('2023-P-0257', abl_int$SampleID)] <- 'P-2023-0257'
abl_int$SampleID[grepl('2023-P-0259', abl_int$SampleID)] <- 'P-2023-0259'

# Quality control: identify and remove empty sequences
abl_int_na <- abl_int[is.na(abl_int$INSTI.Major), ]
cat(sprintf("Empty NGS sequences: %d\n", nrow(abl_int_na)))

# Remove NA values
abl_int <- na.omit(abl_int)
abl_int <- abl_int[2:4]  # Keep only mutations and SampleID

# Remove duplicate entries from multiple sequencing runs
abl_int_dup <- abl_int[duplicated(abl_int), ]
cat(sprintf("Duplicate entries: %d\n", nrow(abl_int_dup)))
abl_int <- abl_int[!duplicated(abl_int), ]

# Import Sanger sequencing data
sanger_int1 <- read.csv('combined/Sanger/reports-Sanger-IN/sequenceSummaries.csv')
sanger_int2 <- read.csv('combined/Sanger/reports-Sanger-run006-IN/sequenceSummaries.csv')
sanger_int <- rbind(sanger_int1, sanger_int2)
sanger_int <- sanger_int[int_cols]

# Standardize Sanger sequence names
sanger_int$Sequence.Name <- sub('i', '', sanger_int$Sequence.Name)

# Map Sanger V-numbers to standardized Sample IDs
sanger_int$SampleID <- sample_vnos$sampleid2[
  match(sanger_int$Sequence.Name, sample_vnos$vnumber)]

# Clean Sanger data
sanger_int <- na.omit(sanger_int)
sanger_int <- sanger_int[2:4]
sanger_int <- sanger_int[!duplicated(sanger_int), ]

# Merge NGS and Sanger data by Sample ID
int_comb <- merge(abl_int, sanger_int, by = 'SampleID')
cat(sprintf("Matched INT pairs: %d\n", nrow(int_comb)))
```

**R Code for Reverse Transcriptase (RT) Data Processing**:

```r
# Define columns for RT mutations
rt_cols <- c('Sequence.Name', 'NNRTI', 'NRTI')

# Import HyDRA NGS data
abl_rt1 <- read.csv('combined/ABL/reports-RT/sequenceSummaries.csv')
abl_rt2 <- read.csv('combined/ABL/report-Run006-RT/sequenceSummaries.csv')
abl_rt <- rbind(abl_rt1, abl_rt2)

# Process NGS data (same standardization as INT)
abl_rt <- abl_rt[rt_cols]
abl_rt$Sequence.Name <- sub('_Consensus_20%', '', abl_rt$Sequence.Name)
abl_rt$SampleID <- sub('DTG-', '', abl_rt$Sequence.Name)
abl_rt$SampleID <- sub('.*ADR-', '', abl_rt$SampleID)
abl_rt$SampleID <- gsub("-(\\d{3})$", "-0\\1", abl_rt$SampleID)
abl_rt$SampleID[grepl('2023-P-0257', abl_rt$SampleID)] <- 'P-2023-0257'
abl_rt$SampleID[grepl('2023-P-0259', abl_rt$SampleID)] <- 'P-2023-0259'

# Quality control
abl_rt_na <- abl_rt[is.na(abl_rt$NNRTI), ]
abl_rt <- na.omit(abl_rt)
abl_rt <- abl_rt[2:4]
abl_rt <- abl_rt[!duplicated(abl_rt), ]

# Import and process Sanger data
sanger_rt1 <- read.csv('combined/Sanger/reports-Sanger-PR-RT/sequenceSummaries.csv')
sanger_rt2 <- read.csv('combined/Sanger/reports-Sanger-run006-PR-RT/sequenceSummaries.csv')
sanger_rt <- rbind(sanger_rt1, sanger_rt2)
sanger_rt <- sanger_rt[rt_cols]

# Clean Sanger sequence names (remove problematic entries)
sanger_rt$Sequence.Name <- sub('i', '', sanger_rt$Sequence.Name)
sanger_rt <- sanger_rt[!grepl('conflct', sanger_rt$Sequence.Name), ]
sanger_rt$Sequence.Name <- sub('\\(2\\)', '', sanger_rt$Sequence.Name)
sanger_rt <- sanger_rt[!grepl('usernput', sanger_rt$Sequence.Name), ]

# Map to Sample IDs
sanger_rt$SampleID <- sample_vnos$sampleid[
  match(sanger_rt$Sequence.Name, sample_vnos$vnumber)]

sanger_rt <- na.omit(sanger_rt)
sanger_rt <- sanger_rt[2:4]

# Merge datasets
rt_comb <- merge(abl_rt, sanger_rt, by = 'SampleID')
cat(sprintf("Matched RT pairs: %d\n", nrow(rt_comb)))
```

**R Code for Protease (PR) Data Processing**:

```r
# Define columns for PR mutations
pr_cols <- c('Sequence.Name', 'PI.Major', 'PI.Accessory')

# Import and process NGS data
abl_pr1 <- read.csv('combined/ABL/reports-PR/sequenceSummaries.csv')
abl_pr2 <- read.csv('combined/ABL/report-Run006-PR/sequenceSummaries.csv')
abl_pr <- rbind(abl_pr1, abl_pr2)
abl_pr <- abl_pr[pr_cols]

# Standardize sample IDs (same process as INT and RT)
abl_pr$Sequence.Name <- sub('_Consensus_20%', '', abl_pr$Sequence.Name)
abl_pr$SampleID <- sub('DTG-', '', abl_pr$Sequence.Name)
abl_pr$SampleID <- sub('.*ADR-', '', abl_pr$SampleID)
abl_pr$SampleID <- gsub("-(\\d{3})$", "-0\\1", abl_pr$SampleID)
abl_pr$SampleID[grepl('2023-P-0257', abl_pr$SampleID)] <- 'P-2023-0257'
abl_pr$SampleID[grepl('2023-P-0259', abl_pr$SampleID)] <- 'P-2023-0259'

# Quality control
abl_pr_na <- abl_pr[is.na(abl_pr$PI.Major), ]
abl_pr <- na.omit(abl_pr)
abl_pr <- abl_pr[2:4]
abl_pr <- abl_pr[!duplicated(abl_pr), ]

# Import and process Sanger data
sanger_pr1 <- read.csv('combined/Sanger/reports-Sanger-PR-RT/sequenceSummaries.csv')
sanger_pr2 <- read.csv('combined/Sanger/reports-Sanger-run006-PR-RT/sequenceSummaries.csv')
sanger_pr <- rbind(sanger_pr1, sanger_pr2)
sanger_pr <- sanger_pr[pr_cols]

# Map to Sample IDs
sanger_pr$SampleID <- sample_vnos$sampleid[
  match(sanger_pr$Sequence.Name, sample_vnos$vnumber)]

sanger_pr <- na.omit(sanger_pr)
sanger_pr <- sanger_pr[2:4]

# Merge datasets
pr_comb <- merge(abl_pr, sanger_pr, by = 'SampleID')
cat(sprintf("Matched PR pairs: %d\n", nrow(pr_comb)))
```

**3. Quality Control Steps**

The following quality control measures ensure data integrity:

```r
# Quality control metrics tracked for each region:
# 1. Empty sequences (samples with NA mutation data)
# 2. Duplicate entries (same sample sequenced in multiple runs)
# 3. Failed sample ID matching between NGS and Sanger

# Example QC summary function
qc_summary <- function(region_name, empty_count, duplicate_count, matched_count) {
  cat(sprintf("\n=== %s Quality Control Summary ===\n", region_name))
  cat(sprintf("Empty sequences removed: %d\n", empty_count))
  cat(sprintf("Duplicate entries removed: %d\n", duplicate_count))
  cat(sprintf("Successfully matched pairs: %d\n", matched_count))
}

# Apply to each region
qc_summary("INT", nrow(abl_int_na), nrow(abl_int_dup), nrow(int_comb))
qc_summary("RT", nrow(abl_rt_na), nrow(abl_rt_dup), nrow(rt_comb))
qc_summary("PR", nrow(abl_pr_na), nrow(abl_pr_dup), nrow(pr_comb))
```

**Quality Metrics**:
- Empty sequences removed: ~25 observations per region
- Duplicate sequences removed: ~68-69 per region
- Final matched pairs: INT (147), RT (118), PR (118)

**4. Mutation Concordance Calculation**

The concordance analysis uses custom functions to parse and compare mutation lists from Stanford HIVdb output:

```r
# =============================================================================
# CORE CONCORDANCE FUNCTIONS
# =============================================================================

# Function 1: Parse comma-separated mutation strings from Stanford HIVdb
clean_and_split <- function(mutation_string) {
  # Handle empty or "None" values
  if (is.na(mutation_string) || mutation_string == "None") {
    return(character(0))  # Return empty character vector
  }
  # Split by comma and trim whitespace
  # Example: "M184V, K65R" becomes c("M184V", "K65R")
  return(trimws(unlist(strsplit(mutation_string, ","))))
}

# Function 2: Calculate concordance level between two mutation lists
calculate_concordance <- function(list1, list2) {
  # Full Concordance: Identical sets (order doesn't matter)
  if (identical(sort(list1), sort(list2))) {
    return("Full Concordance")
  } 
  # Partial Concordance: At least one overlapping mutation
  else if (length(intersect(list1, list2)) > 0) {
    return("Partial Concordance")
  } 
  # No Concordance: No overlapping mutations
  else {
    return("No Concordance")
  }
}

# Function 3: Check if any mutations were detected in a sample
mutation_detected <- function(row, mutation_columns) {
  # Iterate through specified columns
  for (col in mutation_columns) {
    # Return TRUE if any column has mutations (not NA and not "None")
    if (!is.na(row[col]) && row[col] != "None") {
      return(TRUE)
    }
  }
  # Return FALSE if no mutations found
  return(FALSE)
}
```

**Concordance Categories Explained**:

The concordance analysis classifies mutation agreement into three categories:

1. **Full Concordance**: Identical mutations detected by both methods
   - Example: NGS = "M184V, K65R" AND Sanger = "M184V, K65R"
   - Both methods detect the exact same set of mutations

2. **Partial Concordance**: Some mutations overlap, but not all
   - Example: NGS = "M184V, K65R, K103N" AND Sanger = "M184V, K65R"
   - Some agreement exists, but one method detected additional mutations

3. **No Concordance**: No overlapping mutations
   - Example: NGS = "M184V" AND Sanger = "K103N"
   - Completely different mutations detected (potentially different quasispecies)

**5. Region-Specific Concordance Analysis**

**Reverse Transcriptase (RT) Analysis**:

```r
# Prepare RT data with standardized column names
df <- rt_comb
names(df) <- c("SampleID", "NNRTI_NGS", "NRTI_NGS", "NNRTI_Sanger", "NRTI_Sanger")

# Parse mutation strings into lists
df$NRTI_NGS_list <- lapply(df$NRTI_NGS, clean_and_split)
df$NRTI_Sanger_list <- lapply(df$NRTI_Sanger, clean_and_split)
df$NNRTI_NGS_list <- lapply(df$NNRTI_NGS, clean_and_split)
df$NNRTI_Sanger_list <- lapply(df$NNRTI_Sanger, clean_and_split)

# Filter for samples with detected mutations (remove all-negative samples)
mutation_cols <- c("NRTI_NGS", "NRTI_Sanger", "NNRTI_NGS", "NNRTI_Sanger")
df$mutation_detected <- apply(df, 1, function(row) {
  mutation_detected(row, mutation_cols)
})
df_mutations <- df[df$mutation_detected, ]

cat(sprintf("RT samples with mutations: %d\n", length(unique(df_mutations$SampleID))))

# Calculate concordance for NRTI and NNRTI separately
df_mutations$NRTI_concordance <- mapply(
  calculate_concordance, 
  df_mutations$NRTI_NGS_list, 
  df_mutations$NRTI_Sanger_list
)

df_mutations$NNRTI_concordance <- mapply(
  calculate_concordance, 
  df_mutations$NNRTI_NGS_list, 
  df_mutations$NNRTI_Sanger_list
)

# Generate summary statistics
nrti_concordance_summary <- prop.table(table(df_mutations$NRTI_concordance)) * 100
nnrti_concordance_summary <- prop.table(table(df_mutations$NNRTI_concordance)) * 100

# Display results
cat("\nNRTI Concordance Summary:\n")
print(round(nrti_concordance_summary, 2))
cat("\nNNRTI Concordance Summary:\n")
print(round(nnrti_concordance_summary, 2))
```

**Protease (PR) Analysis**:

```r
# Prepare PR data
df2 <- pr_comb

# Parse mutation lists for Major and Accessory mutations
df2$Major_NGS_list <- lapply(df2$PI.Major.x, clean_and_split)
df2$Major_Sanger_list <- lapply(df2$PI.Major.y, clean_and_split)
df2$Accessory_NGS_list <- lapply(df2$PI.Accessory.x, clean_and_split)
df2$Accessory_Sanger_list <- lapply(df2$PI.Accessory.y, clean_and_split)

# Filter for samples with mutations
mutation_cols <- c("PI.Major.x", "PI.Major.y", "PI.Accessory.x", "PI.Accessory.y")
df2$mutation_detected <- apply(df2, 1, function(row) {
  mutation_detected(row, mutation_cols)
})
df2_mutations <- df2[df2$mutation_detected, ]

cat(sprintf("PR samples with mutations: %d\n", length(unique(df2_mutations$SampleID))))

# Calculate concordance separately for Major and Accessory
df2_mutations$Major_concordance <- mapply(
  calculate_concordance, 
  df2_mutations$Major_NGS_list, 
  df2_mutations$Major_Sanger_list
)

df2_mutations$Accessory_concordance <- mapply(
  calculate_concordance, 
  df2_mutations$Accessory_NGS_list, 
  df2_mutations$Accessory_Sanger_list
)

# Generate summaries
major_concordance_summary <- prop.table(table(df2_mutations$Major_concordance)) * 100
accessory_concordance_summary <- prop.table(table(df2_mutations$Accessory_concordance)) * 100

cat("\nPI Major Concordance Summary:\n")
print(round(major_concordance_summary, 2))
cat("\nPI Accessory Concordance Summary:\n")
print(round(accessory_concordance_summary, 2))
```

**Integrase (INT) Analysis**:

```r
# Prepare INT data
df3 <- int_comb

# Parse mutation lists for Major and Accessory mutations
df3$Major_NGS_list <- lapply(df3$INSTI.Major.x, clean_and_split)
df3$Major_Sanger_list <- lapply(df3$INSTI.Major.y, clean_and_split)
df3$Accessory_NGS_list <- lapply(df3$INSTI.Accessory.x, clean_and_split)
df3$Accessory_Sanger_list <- lapply(df3$INSTI.Accessory.y, clean_and_split)

# Filter for samples with mutations
mutation_cols <- c("INSTI.Major.x", "INSTI.Major.y", "INSTI.Accessory.x", "INSTI.Accessory.y")
df3$mutation_detected <- apply(df3, 1, function(row) {
  mutation_detected(row, mutation_cols)
})
df3_mutations <- df3[df3$mutation_detected, ]

cat(sprintf("INT samples with mutations: %d\n", length(unique(df3_mutations$SampleID))))

# Calculate concordance
df3_mutations$Major_concordance <- mapply(
  calculate_concordance, 
  df3_mutations$Major_NGS_list, 
  df3_mutations$Major_Sanger_list
)

df3_mutations$Accessory_concordance <- mapply(
  calculate_concordance, 
  df3_mutations$Accessory_NGS_list, 
  df3_mutations$Accessory_Sanger_list
)

# Generate summaries
insti_major_summary <- prop.table(table(df3_mutations$Major_concordance)) * 100
insti_accessory_summary <- prop.table(table(df3_mutations$Accessory_concordance)) * 100

cat("\nINSTI Major Concordance Summary:\n")
print(round(insti_major_summary, 2))
cat("\nINSTI Accessory Concordance Summary:\n")
print(round(insti_accessory_summary, 2))
```

**6. Statistical Summary and Visualization**

```r
# Create comprehensive summary table
summary_data <- data.frame(
  Region = c("RT", "RT", "PR", "PR", "INT", "INT"),
  MutationType = c("NRTI", "NNRTI", "PI Major", "PI Accessory", 
                   "INSTI Major", "INSTI Accessory"),
  TotalSamples = c(nrow(rt_comb), nrow(rt_comb), 
                   nrow(pr_comb), nrow(pr_comb),
                   nrow(int_comb), nrow(int_comb)),
  SamplesWithMutations = c(
    sum(df_mutations$NRTI_NGS != "None" | df_mutations$NRTI_Sanger != "None"),
    sum(df_mutations$NNRTI_NGS != "None" | df_mutations$NNRTI_Sanger != "None"),
    sum(df2_mutations$PI.Major.x != "None" | df2_mutations$PI.Major.y != "None"),
    sum(df2_mutations$PI.Accessory.x != "None" | df2_mutations$PI.Accessory.y != "None"),
    sum(df3_mutations$INSTI.Major.x != "None" | df3_mutations$INSTI.Major.y != "None"),
    sum(df3_mutations$INSTI.Accessory.x != "None" | df3_mutations$INSTI.Accessory.y != "None")
  )
)

# Display summary
print(summary_data)

# Optional: Export results to CSV for further analysis or reporting
write.csv(df_mutations, "results/RT_concordance_detailed.csv", row.names = FALSE)
write.csv(df2_mutations, "results/PR_concordance_detailed.csv", row.names = FALSE)
write.csv(df3_mutations, "results/INT_concordance_detailed.csv", row.names = FALSE)
write.csv(summary_data, "results/overall_summary.csv", row.names = FALSE)
```

---

