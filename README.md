# weighted-tAI
Three novel weighted equations for calculating tRNA adaptation index - ntAI (weighted codon demand, standard tRNA supply), ctAI (standard codon demand, weighted tRNA supply), and wtAI (weighted codon demand and weighted tRNA supply). Calculate and compare metrics and tRNA pools for multiple organisms. The scripts were written in the context of bacteriophage infection but can be applied to a variety of biological questions.

The scripts should be used in the following order:
1. codon_tables
2. nRSCU
3. ntAI, ctAI, and wtAI
4. separate_comparisons and combined_comparison
5. pool_comparison

The scripts take raw counts data and genome sequence data to generate weighted codon tables for any given organism or pair of organisms. These weighted codon tables are then used to calculate nRSCU, an expression-weighted relative synonymous codon bias. From there, ntAI, ctAI, and wtAI are calculated.

ntAI uses nRSCU and a standard tRNA pool obtained from tRNAscan-SE 2.0 and isolates the effect of gene expression and codon demand on tRNA adaptation. ctAI uses unweighted RSCU and a CPM-weighted tRNA pool to isolate the effect of the expressed tRNA pool on tRNA adaptation. Lastly, wtAI uses nRSCU and supply-weighted tRNA pool to estimate the translational efficiency when both gene expression and tRNA supply are taken into account.

As this project was designed in the context of phage infection, two or more comparisons can be performed. The separate_comparisons script uses separate tRNA pools for each organism. The combined_comparison script uses a combined tRNA pool with both/all organisms to better emulate the conditions during phage infection. The two different sets of tRNA pools can then be compared using pool_comparison.

If you have any questions please feel free to reach out to me at nicole.ross@ufl.edu !
