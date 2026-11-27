## Welcome to the lsaBGC-Pan wiki!
*lsa*BGC-Pan puts together some programs from the original suite (e.g. lsaBGC-Cluster, lsaBGC-See, lsaBGC-ComprehenSeeIve, and GSeeF) and some new programs (e.g. zol, lsaBGC-Reconcile [an updated version of lsaBGC-Divergence], and lsaBGC-Sociate). lsaBGC-Pan works on both bacterial and fungal genomes and can jointly process both antiSMASH and GECCO BGC predictions.
In summary, lsaBGC-Pan is a newer and recommended workflow to the previously available lsaBGC-Easy.py and lsaBGC-EukEasy.py workflows. We plan to continue development of this workflow but maintain support for lsaBGC-Easy.py and lsaBGC-EukEasy.py.

> [!IMPORTANT]
> In comparison to other tools for defining GCFs, *lsa*BGC does not directly aim to bin together BGCs based on whether they underlie the synthesis of the same or very similar metabolites. It is designed to try to resolve orthologous BGCs across genomes (maybe evoGCF would be a better term), with a secondary assumption that such BGCs will result in the production of similar secondary metabolites. As you use *lsa*BGC, please thus think of the GCFs it produces in this sense.

## Contents
1. [overview of *lsa*BGC-Pan](https://github.com/Kalan-Lab/lsaBGC-Pan/wiki/1.-overview-of-lsaBGC%E2%80%90Pan)
2. [comparison of workflows: what's different about lsaBGC-Pan compared to lsaBGC-(Euk)Easy.py](https://github.com/Kalan-Lab/lsaBGC-Pan/wiki/2.-comparison-of-workflows:-what's-different-about-lsaBGC%E2%80%90Pan-compared-to-lsaBGC%E2%80%90(Euk)Easy.py)
3. [installation guide](https://github.com/Kalan-Lab/lsaBGC-Pan/wiki/3.-installation-guide)
4. [tutorial on GECCO based analysis of BGCs from *Cutibacterium avidum* and *Cutibacterium acnes*](https://github.com/Kalan-Lab/lsaBGC-Pan/wiki/4.-tutorial-on-GECCO-based-analysis-of-BGCs-from-Cutibacterium-avidum-and-Cutibacterium-acnes)
5. [tutorial on joint AntiSMASH & GECCO analysis of BGCs from *Streptomyces olivaceus*](https://github.com/Kalan-Lab/lsaBGC-Pan/wiki/5.-tutorial-on-joint-AntiSMASH-&-GECCO-analysis-of-BGCs-from-Streptomyces-olivaceus)
6. [tutorial on AntiSMASH analysis of BGCs from *Aspergillus flavus*](https://github.com/Kalan-Lab/lsaBGC-Pan/wiki/6.-tutorial-on-AntiSMASH-analysis-of-BGCs-from-Aspergillus-flavus)
7. [guide to parameter selections during mid-way break](https://github.com/Kalan-Lab/lsaBGC-Pan/wiki/7.-guide-to-parameter-selections-during-midway-break)
8. [explanation of final spreadsheet and visual reports](https://github.com/Kalan-Lab/lsaBGC-Pan/wiki/8.-explanation-of-final-spreadsheet-and-visual-reports)
9. [details on new modules: lsaBGC-Reconcile and lsaBGC-Sociate](https://github.com/Kalan-Lab/lsaBGC-Pan/wiki/9.-details-on-new-modules:-lsaBGC%E2%80%90Reconcile-and-lsaBGC%E2%80%90Sociate)
10. [comparison of OrthoFinder and bofasa orthology inference for *Streptomyces olivaceus*](https://github.com/Kalan-Lab/lsaBGC-Pan/wiki/10.-comparison-of-OrthoFinder-and-bofasa-orthology-inference-for-Streptomyces-olivaceus)

## Example Commands:

Perform analysis using a directory of AntiSMASH results as input:

```bash
lsaBGC-Pan -a AntiSMASH_Results/ -o Pan_Results/ -c 10
```

Provide a directory of AntiSMASH results as input and incorporate GECCO BGC predictions as well:

```bash
lsaBGC-Pan -a AntiSMASH_Results/ -o Pan_Results/ -c 10 -rg
```

Provide a directory of genomes in FASTA format for GECCO-based BGC predictions and analysis (only works for bacteria): 

```bash
lsaBGC-Pan -g Directory_of_Genomes_in_FASTA/ -o Pan_Results/ -c 10
```

## Usage

```
Usage: lsaBGC-Pan [-h] [-a ANTISMASH_RESULTS_DIRECTORY] [-g GENOMES [GENOMES ...]] [-pg PRECOMPUTED_GECCO_DIRECTORY] -o OUTPUT_DIRECTORY [-f] [-k] [-rg] [-up] [-uo] [-brs BOFASA_ROOTING_SEEDS]
                  [-omc] [-ohq] [-hqp] [-cs CORE_PROPORTION] [-mcs MAX_CORE_GENES] [-pic POPULATION_IDENTITY_CUTOFF] [-mpf MANUAL_POPULATIONS_FILE] [-ci CLUSTER_INFLATION] [-cj CLUSTER_JACCARD]
                  [-cr CLUSTER_SYNTENIC_CORRELATION] [-cc CLUSTER_CONTAINMENT] [-x] [-y] [-nb] [-zp ZOL_PARAMETERS] [-zhq] [-zl] [-ed EDGE_DISTANCE] [-hqr] [-rash] [-at ALIGNMENT_TIMEOUT] [-py]
                  [-c THREADS]

       __              ___   _____  _____
      / /  ___ ___ _  / _ ) / ___/ / ___/
     / /  (_-</ _ `/ / _  |/ (_ / / /__
    /_/  /___/\_,_/ /____/ \___/  \___/
    **********************************************************************************************************
    Program: lsaBGC-Pan
    Author: Rauf Salamzade
    Affiliation: Kalan Lab, UW Madison, Department of Medical Microbiology and Immunology

    QUICK DESCRIPTION:
    Workflow to run a pan-genome analysis of biosynthetic gene clusters for a single genus or species.
    https://github.com/Kalan-Lab/lsaBGC-Pan/

    **********************************************************************************************************
    NOTES & CONSIDERATIONS:

    * Check out the documentation at: https://github.com/Kalan-Lab/lsaBGC-Pan/wiki
    * Either provide an antiSMASH results directory or a directory with genomes (not both!).
    * lsaBGC-Pan does not have all the functionalities of the original lsaBGC suite to make things simpler
      and more straightforward. In particular, lsaBGC-(Auto)Expansion, which helped with scalability is
      excluded because its usage generally requires more careful consideration and manual curation. Thus, to
      make sure your analysis runs in a relatively timely manner, the program is restricted to handling data
      from 4-200 genomes.
          - Consider using tools for dereplication/strain-clustering (such as skDER/CiDDER, dRep, PopPunk,
            or treemmer) to prune down your set of genomes if you have more than 200.
          - Alternatively, the upper limit can be lifted with --ignore-upperbound-limit (-x).
    * Before the first run, set up the annotation databases used by zol and bofasa with: lsaBGC-Pan setup
      (see "lsaBGC-Pan setup -h" for options, e.g. --minimal to only download what lsaBGC-Pan needs).
    * By default, bofasa (https://github.com/raufs/bofasa) is used for orthology inference. It is designed for
      orthology inference across multiple bacterial species and prioritizes accuracy over speed. It requires its
      databases (Pfam and ISfinder) to be set up beforehand via "lsaBGC-Pan setup".
    * Panaroo (--use-panaroo) can be used instead, but should only be used if working with genomes belonging to
      a single bacterial species. OrthoFinder can also be requested explicitly (--use-orthofinder).
    * Specifying fungal mode makes sure OrthoFinder is being used and that antiSMASH results were provided.
      GECCO is not designed for fungal genomes. In addition, customized processing designed for bacterial
      genomics is not performed and a more direct extraction of hierarchical orthogroups is applied.
        * Precomputed GECCO results (e.g. from nf-core/funcscan) can be provided with --precomputed-gecco-directory
          together with the genomes (-g) GECCO was run on. The directory should contain one subdirectory per
          sample - named exactly as the genome FASTA file (minus extension) - with the GECCO "run" results
          (*.clusters.tsv and cluster GenBank files) for that genome. lsaBGC-Pan still performs its own gene-calling
          and recreates BGC GenBank files from it using the GECCO BGC coordinates, types, and domain annotations.
          Scaffold names and sequences are validated to make sure GECCO results correspond to the genomes provided.
        * The name of the sample-specific antiSMASH results directory will be used as the sample name, not the
          name of the full-genome GenBank file within it. So the sample name will be controlled by the antiSMASH
          argument --output-dir and not --output-basename.

    **********************************************************************************************************
    OVERVIEW OF WORKFLOW STEPS:

    PART 1
    ----------------------------------------------------------------------------------------------------------
        - Step 1: Assess inputs provided
        - Step 1a: If genomes are provided, perform gene-calling with p(y)rodigal and annotate BGCs with GECCO
                   (or use precomputed GECCO results if provided)
        - Step 1b: If antiSMASH results are provided, extract genes from full genome GenBank files. If GECCO
                   is requested, then it will also be run and overlapping GECCO and antiSMASH BGC regions will
                   be consolidated by taking the larger region.
        - Step 2: Run bofasa (default), Panaroo, or OrthoFinder (fungal mode) for orthology inference.
        - Step 3: Create species tree/phylogeny from (near-) core ortholog groups.
        - Step 4: Infer populations (will do so at multiple "core AAI" cutoffs) .
        - Step 5: Run lsaBGC-Cluster to determine evolutionary GCFs (first in parameter-testing mode to assess
                  clustering parameters, followed by the final clustering with the specified parameters)
                  .

    BREAK (optional - but recommended - can be skipped by issuing --no-break)
    ----------------------------------------------------------------------------------------------------------
        - Step 6a: Manually examine which parameters make the most sense for evolutionary clustering of GCFs.
                   Afterwards, restart the workflow with the gene cluster clustering parameters adapted.
        - Step 6b: Manually assess how population designations structure along the species tree with different
                   core AAI cutoffs and, if desired, adjust population designations.

    PART 2
    ----------------------------------------------------------------------------------------------------------
        - Step 7: Parallel running of zol and cgc per GCF.
        - Step 8: Parallel running of GSeeF, lsaBGC-See, and lsaBGC-ComprehenSeeIve per GCF.
        - Step 9: Parallel running of lsaBGC-MIBiGMapper.
        - Step 10: Run lsaBGC-Reconcile.
                - Step 11: Run lsaBGC-Sociate.
        - Step 12: Create consolidated report of zol, lsaBGC-MIBiGMapper, lsaBGC-Reconcile, and lsaBGC-Sociate
                   results .
    **********************************************************************************************************

Options:
  -h, --help            show this help message and exit
  -a, --antismash-results-directory ANTISMASH_RESULTS_DIRECTORY
                        A directory with subdirectories corresponding to antiSMASH results
                        per sample/genome [Optional].
  -g, --genomes GENOMES [GENOMES ...]
                        Paths to genomes or directories with genomes in FASTA format.
                        Will run GECCO for BGC-predictions [Optional].
  -pg, --precomputed-gecco-directory PRECOMPUTED_GECCO_DIRECTORY
                        A directory with subdirectories corresponding to precomputed GECCO
                        results per sample/genome. Requires genomes GECCO was run on to
                        also be provided via -g/--genomes [Optional].
  -o, --output-directory OUTPUT_DIRECTORY
                        Parent output/workspace directory.
  -f, --fungal          Specify if input are from fungal genomes. Only possible
                        if antiSMASH results are provided.
  -k, --keep-locus-tags
                        Attempt to keep original locus tags in antiSMASH GenBank
                        files - if locus tag is missing for one or more CDS
                        features new ones will be generated for the sample (experimental).
  -rg, --run-gecco      If antiSMASH results are provided also run GECCO for
                        annotation of BGCs.
  -up, --use-panaroo    Use Panaroo instead of bofasa (the default) for orthology inference.
                        Recommended only if investigating a single bacterial species.
  -uo, --use-orthofinder
                        Use OrthoFinder instead of bofasa (the default) for orthology
                        inference. Automatically used in fungal mode.
  -brs, --bofasa-rooting-seeds BOFASA_ROOTING_SEEDS
                        The maximum number of nodes bofasa tries for rooting (passed to
                        "bofasa run -rs"); a random sampling is performed. Only applies
                        when bofasa is used [Default is 1; uses midpoint rooting].
  -omc, --run-coarse-orthofinder
                        Use coarse clustering for orthogroups in OrthoFinder (if used) instead
                        of the more resolute hierarchical determined homolog groups.
                        There are some advantages to coarse OGs, including their
                        construction being deterministic.
  -ohq, --run-msa-orthofinder
                        Run OrthoFinder using multiple sequence alignments instead of
                        DendroBlast to determine hierarchical ortholog groups.
  -hqp, --high-quality-phylogeny
                        Prioritize quality over speed for phylogeny construction.
  -cs, --core-proportion CORE_PROPORTION
                        What proportion of genomes single-copy orthogroups need to be
                        found in to be used for species tree construction [Default is 0.9].
  -mcs, --max-core-genes MAX_CORE_GENES
                        The maximum number of single copy (near-)core orthogroups to
                        use [Default is 500].
  -pic, --population-identity-cutoff POPULATION_IDENTITY_CUTOFF
                        The core-genome identity cutoff used to define pairs of genomes as
                        belonging to the same group/population [Default is 99.0].
  -mpf, --manual-populations-file MANUAL_POPULATIONS_FILE
                        Tab delimited file for manual mapping of samples to different
                        populations/clades.
  -ci, --cluster-inflation CLUSTER_INFLATION
                        The MCL inflation parameter for clustering BGCs into GCFs [Default
                        is 0.8].
  -cj, --cluster-jaccard CLUSTER_JACCARD
                        Cutoff for Jaccard similarity of homolog groups shared between two
                        BGCs [Default is 50.0].
  -cr, --cluster-syntenic-correlation CLUSTER_SYNTENIC_CORRELATION
                        The minimal absolute correlation coefficient of gene order (for single-copy
                        orthogroups shared, at least 3 needed) between two BGCs required for
                        considering them as a pair prior to MCL [Default is 0.4].
  -cc, --cluster-containment CLUSTER_CONTAINMENT
                        Cutoff for percentage of OGs for a gene cluster near a contig edge
                        to be found within the comparing gene cluster for the pair to be
                        considered in MCL (the syntenic correlation cutoff must still be met) [Default
                        is 70.0]
  -x, --ignore-upperbound-limit
                        Allow analysis of more than 200 genomes (also passes --ignore-upperbound-limit
                        to bofasa if it is used). Runtime and memory can grow substantially, consider
                        dereplicating genomes (e.g. with skDER/CiDDER) first.
  -y, --yes, --resume   Automatically continue (resume) if the output directory already exists
                        instead of prompting - checkpoint files will be used to skip completed
                        steps. Needed for resuming in non-interactive settings (e.g. Docker
                        or batch jobs), such as after the break following step 5.
  -nb, --no-break       No break after step 5 to assess GCF clustering and population
                        stratification and adapt parameters.
  -zp, --zol-parameters ZOL_PARAMETERS
                        The parameters to run zol analyses with - please surround by quotes,
                        e.g. "-am muscle" (requires zol >= 1.8.0) [Default is ""].
  -zhq, --zol-high-quality-preset
                        Use preset of options for performing high-quality and comprehensive zol
                        analyses instead of prioritizing speed (runs zol with: -am muscle -s -b).
  -zl, --zol-keep-multi-copy
                        Include all GCF instances in zol analysis, not just the most
                        representative instance from each sample/genome.
  -ed, --edge-distance EDGE_DISTANCE
                        Distance in bp to scaffold/contig edge to be considered potentially
                        fragmented. Used in GCF clustering (related to --cluster-containment
                        parameter) and zol conservation computations [Default is 5000].
  -hqr, --high-quality-reconcile
                        Perform high-quality alignment for reconcile analysis.
  -rash, --report-all-sociate-hits
                        Report all significant pyseer hits with 'notes' - usually
                        indicate some general issue - should be examined with caution:
                        https://pyseer.readthedocs.io/en/master/usage.html#notes-field.
  -at, --alignment-timeout ALIGNMENT_TIMEOUT
                        The timeout in seconds for constructing protein alignments using
                        MUSCLE during lsaBGC-Reconcile and lsaBGC-Sociate - to prevent long
                        runs due to stragglers/abnormally large orthogroups [Default is
                        1800 (30 minutes)].
  -py, --use-prodigal   Use prodigal instead of pyrodigal (only if genomes are provided - not
                        relevant if antiSMASH results provided).
  -c, --threads THREADS
                        Total number of threads/processes to use. Recommend increasing as much
                        as possible. [Default is 4].
```