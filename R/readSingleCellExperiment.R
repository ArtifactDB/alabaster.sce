#' Read a SingleCellExperiment from disk
#'
#' Read a \link[SingleCellExperiment]{SingleCellExperiment} object from its on-disk representation.
#' This is usually not directly called by users, but is instead called by dispatch in \code{\link[alabaster.base]{readObject}}.
#'
#' @param path String containing a path to a directory, itself created using the \code{\link[alabaster.base]{saveObject}} method for \link[SingleCellExperiment]{SingleCellExperiment} objects.
#' @param metadata Named list of metadata for this object, see \code{\link[alabaster.base]{readObjectFile}} for details.
#' @param ... Further arguments passed to \code{\link[alabaster.se]{readRangedSummarizedExperiment}} and internal \code{\link[alabaster.base]{altReadObject}} calls.
#' 
#' @return A \link[SingleCellExperiment]{SingleCellExperiment} object.
#'
#' @author Aaron Lun
#'
#' @seealso
#' \code{"\link{saveObject,SingleCellExperiment-method}"}, to save the SingleCellExperiment to disk.
#'
#' @examples
#' # Mocking up an SCE:
#' mat <- matrix(rpois(10000, 10), ncol=10)
#' colnames(mat) <- letters[1:10]
#' rownames(mat) <- sprintf("GENE_%i", seq_len(nrow(mat)))
#'
#' se <- SingleCellExperiment(list(counts=mat))
#' se$stuff <- LETTERS[1:10]
#' se$blah <- runif(10)
#' reducedDims(se) <- list(
#'     PCA=matrix(rnorm(ncol(se)*10), ncol=10),
#'     TSNE=matrix(rnorm(ncol(se)*2), ncol=2)
#' )
#' altExps(se) <- list(spikes=SummarizedExperiment(list(counts=mat[1:2,])))
#'
#' # Staging it: 
#' tmp <- tempfile()
#' saveObject(se, tmp)
#' readObject(tmp)
#'
#' @export
#' @importFrom alabaster.se readRangedSummarizedExperiment loadSummarizedExperiment
#' @import SingleCellExperiment alabaster.base 
#' @importFrom jsonlite fromJSON
readSingleCellExperiment <- function(path, metadata, ...) {
    se <- readRangedSummarizedExperiment(path, metadata, ...) # see comments in readRangedSummarizedExperiment in alabaster.se.
    se <- as(se, "SingleCellExperiment")

    rddir <- file.path(path, "reduced_dimensions")
    if (file.exists(rddir)) {
        reddim.names <- fromJSON(file.path(rddir, "names.json"))
        all.reddims <- vector("list", length(reddim.names))
        for (y in seq_along(reddim.names)) {
            all.reddims[[y]] <- altReadObject(file.path(rddir, y - 1L), ...)
        }
        names(all.reddims) <- reddim.names
        reducedDims(se, withDimnames=FALSE) <- all.reddims
    }

    aedir <- file.path(path, "alternative_experiments")
    if (file.exists(aedir)) {
        altexp.names <- fromJSON(file.path(aedir, "names.json"))
        all.altexps <- vector("list", length(altexp.names))
        for (y in seq_along(altexp.names)) {
            all.altexps[[y]] <- altReadObject(file.path(aedir, y - 1L), ...)
        }
        names(all.altexps) <- altexp.names 
        altExps(se, withDimnames=FALSE) <- all.altexps
    }

    info <- metadata$single_cell_experiment
    main.nm <- info$main_experiment_name
    if (!is.null(main.nm)) {
        mainExpName(se) <- main.nm
    }

    se
}
