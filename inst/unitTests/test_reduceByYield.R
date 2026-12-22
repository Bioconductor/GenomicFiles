fl <- system.file(package="Rsamtools", "extdata", "ex1.bam")

test_reduceByYield_init_parallel <- function()
{
    ## See https://github.com/Bioconductor/GenomicFiles/issues/5
    ## 'init' must be forwarded to bpiterate() too, not just used in the
    ## serial code path, so that parallel=TRUE and parallel=FALSE agree.
    bf <- Rsamtools::BamFile(fl, yieldSize=500)
    YIELD <- function(X, ...) {
        flag <- Rsamtools::scanBamFlag(isUnmappedQuery=FALSE)
        param <- Rsamtools::ScanBamParam(flag=flag, what="seq")
        Rsamtools::scanBam(X, param=param, ...)[[1]][["seq"]]
    }
    MAP <- function(value, ...)
        Biostrings::alphabetFrequency(value, collapse=TRUE)
    REDUCE <- `+`

    init <- Biostrings::alphabetFrequency(Biostrings::DNAStringSet())
    init <- setNames(rep(100, ncol(init)), colnames(init))

    serial <- reduceByYield(bf, YIELD, MAP, REDUCE, parallel=FALSE, init=init)
    parallel <- reduceByYield(bf, YIELD, MAP, REDUCE, parallel=TRUE, init=init)
    checkIdentical(serial, parallel)
}
