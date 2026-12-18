# PGLS con tre stati di fenotipo delle caste
La seguente folder racchiude i risultati ottenuti dalle analisi PGLS, che è stata eseguita mediante lo [script](../00_instruction/pgls_three_pheno.R) il quale è stato eseguito tramite lo [script snakemake](../00_instruction/snakefile_pgls_three_pheno.smk) 


```bash
snakemake -s snakefile_pgls_three_pheno.smk --cores 1
```

A differenza delle precedenti analisi, sono stati modificati gli input per studiare in modo più completo il polimorfismo della casta delle operaie. Nello specifico, [l'albero utilizzato](../../02_orthology/05_tree/02_tree_dropped_tip) racchiude 170 specie di formiche `tree_pruned.nwk`.

In aggiunta, per questa analisi PGLS, l'informazione dei motivi utilizzata per la regressione è la conta dei motivi all'interno della sequenza regolatrice selezionata (a differenza della precedente analisi PGLS che sfruttava il punteggio sviluppato dal motivo in associazione con il genoma delle specie)


Sono analizzati distintamente i tre fenotipi delle caste: Monomorfiche, Dimorfiche e Polimorfiche.
Il modello testato è (count ~ castes) con lambda di Pagel stimata per massima verosimiglianza. Per ogni singolo ortogruppo è stato stimato un singolo modello PGLS, ponendo lo stato delle caste come fattore a tre livelli (con lo stato monomorfico identificato come livello base) da cui sono state ottenuti due contrasti:
- dimorfiche contro monomorfiche
- polimorfiche contro monomorfiche


## Applicazione della correzione FDR
Dato l'elevato quantitativo di test eseguiti per questa analisi (oltre 5 milioni), si è optato per applicare la correzione FDR ai p-value ottenuti mediante la correzione BH. La correzione eseguita è calcolata singolarmente per ciascun motivo e non globalmente accorpando tutti i risultati.
In ogni cartella dei motivi è stato creato un ulteriore file `pgls_castes_fdr.csv`, dentro al quale è stata inserita come quarta colonna il valore dell'FDR per ogni ortogruppo 
```bash
for i in MA*; do
    [ -s "$i/pgls_castes_fdr.csv" ] || continue
    Rscript -e "
        df <- read.csv('$i/pgls_castes_fdr.csv')

        # FDR (Benjamini-Hochberg) calcolato separatamente per ogni contrasto
        df\$FDR <- NA_real_
        ok <- complete.cases(df[, c('P_value', 'Contrast')])
        for (cn in unique(df\$Contrast[ok])) {
            idx <- ok & df\$Contrast == cn
            df\$FDR[idx] <- p.adjust(df\$P_value[idx], method = 'BH')
        }

        # Reorder so FDR is column 4 (after the first 3 columns)
        rest <- setdiff(names(df)[-c(1:3)], 'FDR')
        df <- df[, c(names(df)[1:3], 'FDR', rest)]

        write.csv(df, '$i/pgls_castes_fdr.csv', row.names = FALSE)
    "
done
```
