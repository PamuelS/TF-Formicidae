# PGLS con tre stati di fenotipo delle caste
La seguente folder racchiude i risultati ottenuti dalle analisi PGLS, che è stata eseguita mediante lo [script](../00_instruction/pgls_three_pheno.R) il quale è stato eseguito tramite lo [script snakemake](../00_instruction/snakefile_pgls_three_pheno.smk) 


```bash
snakemake -s snakefile_pgls_three_pheno.smk --cores 1
```

A differenza delle precedenti analisi, sono stati modificati gli input per studiare in modo più completo il polimorfismo della casta delle operaie. Nello specifico, [l'albero utilizzato](../../02_orthology/05_tree/02_tree_dropped_tip) racchiude 170 specie di formiche `tree_pruned.nwk`.

In aggiunta, per questa analisi PGLS, l'informazione dei motivi utilizzata per la regressione è la conta dei motivi all'interno della sequenza regolatrice selezionata (a differenza della precedente analisi PGLS che sfruttava il punteggio sviluppato dal motivo in associazione con il genoma delle specie)
