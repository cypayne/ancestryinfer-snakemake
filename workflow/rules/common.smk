# 

import os
import warnings
import pandas as pd
from snakemake.utils import validate
from snakemake.utils import min_version

min_version("8.0")
container: "continuumio/miniconda3:4.8.2"

###### Config file and sample sheets #####

# format the read list and add a column called sample, which is the read1
# file name with the R1 suffix (e.g. ".R1.fastq.gz") removed
read_list = pd.read_table(config["read_list"], dtype=str, names=["read1", "read2"])
read_list['sample'] = read_list['read1'].str.split('/').str[-1].str.split('_').str[0]

read_list = pd.read_table(config["read_list"], dtype=str, names=["read1", "read2"])
r1_suffix = r'[._]R?1\.f(ast)?q(\.gz)?$'
fname = read_list['read1'].str.strip().str.split('/').str[-1]
bad = fname[~fname.str.contains(r1_suffix, regex=True)]
if len(bad):
    raise ValueError(f"read1 files without a recognizable R1 suffix: {bad.tolist()}")
read_list['sample'] = fname.str.replace(r1_suffix, '', regex=True)
dups = read_list['sample'][read_list['sample'].duplicated()]
if len(dups):
    raise ValueError(f"duplicate sample names in read list: {dups.unique().tolist()}")

read_list = read_list.set_index(["sample"],drop=False)

sample_list = list(read_list["sample"].unique())
print(sample_list, file=sys.stderr)

# set global variables
og_genome1 = config["genome1"]
og_genome2 = config["genome2"]
genome1 = config["genome1"]+"_chr-renamed"
genome2 = config["genome2"]+"_chr-renamed"
aims = f"results/ref/all_AIMs_{genome1}_{genome2}"

##### Wildcard constraints #####

wildcard_constraints:
    sample="|".join(re.escape(s) for s in sample_list),
    read_list="|".join(read_list),
    genome="|".join(re.escape(g) for g in [genome1, genome2]),


##### Helper functions #####

def get_fastq(wildcards):
    """Get fastq files of given sample-unit."""
    fastqs = read_list.loc[(wildcards.sample), ["read1", "read2"]].dropna()
    return {"read1": fastqs.read1, "read2": fastqs.read2}

def get_reads_to_map(wildcards):
    """Trimmed reads if config trim_reads is True, otherwise raw reads."""
    if config.get("trim_reads", True):
        return expand("results/trimmed/{sample}.{r}.fastq.gz",
                      sample=wildcards.sample, r=[1, 2])
    fq = get_fastq(wildcards)
    return [fq["read1"], fq["read2"]]

def get_read_group(wildcards):
    """Denote sample name and platform in read group."""
    return r"-M -R '@RG\tID:{sample}_{sample}_lib_flowcell_lane_barcode\tSM:{sample}\tPL:illumina\tLB:hyblib1\tPU:flowcell.lane.barcode'".format(
        sample=wildcards.sample,
    )

#def get_subset_read_list(wildcards):
#    """Return a list of id files, each containing one sample: """
#    """trimmed_fq1_path\ttrimmed_fq2_path"""
#    with open("read_list.txt."+wildcards.sample, 'w') as f:
#        f.write(wildcards.sample+".1.fastq.gz\t"+wildcards.sample+".2.fastq.gz")
#    return {"read_list": expand("read_list.txt.{sample}", sample=wildcards.sample)}

def get_sample_bams(wildcards):
    """Get all aligned reads of given sample."""
    return expand(
        "results/bqsr-round-{{bqsr_round}}/mkdup/{sample}---{unit}.bam",
        sample=wildcards.sample,
        unit=units.loc[wildcards.sample].unit,
    )

## write list of parental files to a hybrid list file
#def generate_parent_list(samples):
#    with open("HMM.parental.files.list_allchrs", 'w') as f:
#        for s in samples:
#            f.write(s+".1.fastq.gz_allchrs.sam.hmm.combinedparental.format\n")
#        return "HMM.parental.files.list_allchrs" 

## write list of hybrid files to a hybrid list file
#def generate_hybrid_list(samples):
#    with open("HMM.hybrid.files.list_allchrs", 'w') as f:
#        for s in samples:
#            f.write(s+".1.fastq.gz_allchrs.sam.hmm.combined.pass.formatted\n")
#    return "HMM.hybrid.files.list_allchrs" 


