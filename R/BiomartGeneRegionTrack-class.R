#' @include GeneRegionTrack-class.R
NULL

## BiomartGeneRegionTrack Class ----------------------------------------------

#' BiomartGeneRegionTrack class (defunct constructor)
#'
#' The `BiomartGeneRegionTrack()` constructor is defunct: it fetched gene
#' models from the Ensembl BioMart service, which is being retired. Build a
#' [`GeneRegionTrack`][GeneRegionTrack-class] from a `TxDb` or `EnsDb` object
#' instead, for example from an Ensembl GTF file via
#' `txdbmaker::makeTxDbFromGFF()` or from an `EnsDb` provided by
#' `AnnotationHub` (see the `ensembldb` package).
#'
#' The `BiomartGeneRegionTrack` class itself is kept, without the former
#' `biomart` and `filter` slots, so that existing objects such as the example
#' data sets can still be loaded and plotted. It is a plain
#' [`GeneRegionTrack`][GeneRegionTrack-class] with default fill colors for
#' the Ensembl gene biotypes.
#'
#' @param ... Ignored.
#'
#' @name BiomartGeneRegionTrack-class
#'
#' @return
#'
#' The constructor function always signals a defunct error.
#'
#' @author Florian Hahne
#'
#' @inherit GdObject-class seealso
#'
#' @examples
#' \dontshow{
#' ## Load some sample data
#' data(bmTrack)
#' }
#'
#' \dontshow{
#' ## For some annoying reason the postscript device does not know about
#' ## the sans font
#' if (!interactive()) {
#'     font <- ps.options()$family
#'     displayPars(bmTrack) <- list(fontfamily = font, fontfamily.title = font)
#' }
#' }
#'
#' ## Plotting
#' plotTracks(bmTrack)
#'
#' ## Track names
#' names(bmTrack)
#' names(bmTrack) <- "foo"
#' plotTracks(bmTrack)
#'
#' ## Subsetting and splitting
#' subTrack <- subset(bmTrack, from = 26700000, to = 26705000)
#' length(subTrack)
#' ## Selecting all features for the first transcript only
#' mytx <- sort(transcript(bmTrack))[[1]]
#' subTrack <- bmTrack[transcript(bmTrack) == mytx]
#' split(bmTrack, transcript(bmTrack))
#'
#' ## Accessors
#' start(bmTrack)
#' end(bmTrack)
#' width(bmTrack)
#' position(bmTrack)
#' width(subTrack) <- width(subTrack) + 100
#'
#' strand(bmTrack)
#' strand(subTrack) <- "-"
#'
#' chromosome(bmTrack)
#' chromosome(subTrack) <- "chr7"
#'
#' genome(bmTrack)
#' genome(subTrack) <- "mm10"
#'
#' range(bmTrack)
#' ranges(bmTrack)
#'
#' ## Annotation
#' identifier(bmTrack)
#' identifier(bmTrack, "lowest")
#' identifier(subTrack) <- "bar"
#'
#' feature(bmTrack)
#' feature(subTrack) <- "foo"
#'
#' exon(bmTrack)
#' exon(subTrack) <- letters[seq_len(length(subTrack))]
#'
#' gene(bmTrack)
#' gene(subTrack) <- "bar"
#'
#' symbol(bmTrack)
#' symbol(subTrack) <- "foo"
#'
#' transcript(bmTrack)
#' transcript(subTrack) <- c("foo")
#' chromosome(subTrack) <- "chr7"
#' plotTracks(subTrack)
#'
#' values(bmTrack)
#'
#' ## Grouping
#' group(bmTrack)
#' group(subTrack) <- "Group 1"
#' transcript(subTrack)
#' plotTracks(subTrack)
#'
#' ## Stacking
#' stacking(bmTrack)
#' stacking(bmTrack) <- "dense"
#' plotTracks(bmTrack)
#'
#' ## coercion
#' as(bmTrack, "data.frame")
#' as(bmTrack, "UCSCData")
#'
#' ## HTML image map
#' coords(bmTrack)
#' tags(bmTrack)
#' bmTrack <- plotTracks(bmTrack)$foo
#' coords(bmTrack)
#' tags(bmTrack)
#' @exportClass BiomartGeneRegionTrack
setClass(
    "BiomartGeneRegionTrack",
    contains = "GeneRegionTrack",
    prototype = prototype(
        columns = c("feature", "transcript", "symbol", "gene", "rank"),
        name = "BiomartGeneRegionTrack",
        dp = DisplayPars(
            C_segment = "burlywood4",
            D_segment = "lightblue",
            J_segment = "dodgerblue2",
            Mt_rRNA = "yellow",
            Mt_tRNA = "darkgoldenrod",
            Mt_tRNA_pseudogene = "darkgoldenrod1",
            V_segment = "aquamarine",
            miRNA = "cornflowerblue",
            miRNA_pseudogene = "cornsilk",
            misc_RNA = "cornsilk3",
            misc_RNA_pseudogene = "cornsilk4",
            protein_coding = "#FFD58A",
            pseudogene = "brown1",
            rRNA = "darkolivegreen1",
            rRNA_pseudogene = "darkolivegreen",
            retrotransposed = "blueviolet",
            scRNA = "gold4",
            scRNA_pseudogene = "darkorange2",
            snRNA = "coral",
            snRNA_pseudogene = "coral3",
            snoRNA = "cyan",
            snoRNA_pseudogene = "cyan2",
            tRNA_pseudogene = "antiquewhite3",
            utr3 = "#FFD58A",
            utr5 = "#FFD58A"
        )
    )
)

## Constructor ---------------------------------------------------------------

#' @describeIn BiomartGeneRegionTrack-class Defunct constructor function.
#' @export
BiomartGeneRegionTrack <- function(...) {
    .Defunct(
        new = "GeneRegionTrack",
        package = "Gviz",
        msg = paste(
            "'BiomartGeneRegionTrack' is defunct because Ensembl BioMart",
            "is being retired. Use 'GeneRegionTrack()' with a TxDb (e.g.",
            "from 'txdbmaker::makeTxDbFromGFF()' on an Ensembl GTF file)",
            "or an EnsDb (e.g. from AnnotationHub) instead."
        )
    )
}
