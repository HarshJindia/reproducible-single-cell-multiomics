resolve_genes <- function(requested) {

    idx <- match(
        toupper(requested),
        rna_upper
    )

    unique(
        rna_genes[
            idx[!is.na(idx)]
        ]
    )
}
