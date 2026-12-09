MOTIFS = glob_wildcards("../../03_tf_research/05_aggregate/02_totalscore/totalscore_{motif}.tsv").motif
PHENOTYPES = ["pgls1_parasitism", "pgls2_larval_feeding", "pgls3_cocoon", "pgls4a_wings_ergatoid", "pgls4b_wings_brachypterous", "pgls5_castes", "pgls6a_queens_binary", "pgls6b_queens_ordered"]

rule all:
	input:
		expand("../03_pgls_three_pheno/{motif}/pgls5_castes.csv", motif=MOTIFS, phenotype=PHENOTYPES)

rule pgls_phenotypes:
	input:
		tree = "tree_pruned.nwk",
		phenotypes = "updated_dataset.tsv",
		motifs     = "../../03_tf_research/05_aggregate/01_count/count_{motif}.tsv"
	output:
		# L'ordine di inserimento degli output non è casuale ma segue l'ordine di esecuzione delle analisi
		pgls5  = "../03_pgls_three_pheno/{motif}/pgls5_castes.csv"
		#pgls3 = "../01_pgls_results/{motif}/pgls3_cocoon.csv"
	log:
		"../03_pgls_three_pheno/{motif}/logs/pgls_phenotypes.log"
	params:
		cores = "3"
	shell:
		# alternative way to run the script so that the parallelization can work properly setting the arguments for the Rscript
		"OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 Rscript pgls_three_pheno.R {input.tree} {input.phenotypes} {input.motifs} {params.cores} {output.pgls5}"
