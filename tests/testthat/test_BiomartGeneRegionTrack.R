test_that("BiomartGeneRegionTrack constructor is defunct", {
    expect_error(BiomartGeneRegionTrack(), class = "defunctError")
})

test_that("bundled BiomartGeneRegionTrack data sets still load", {
    for (ds in c("bmTrack", "biomTrack", "biomTrack2", "alTrackGenes")) {
        env <- new.env()
        data(list = ds, package = "Gviz", envir = env)
        obj <- get(ls(env), envir = env)
        expect_s4_class(obj, "BiomartGeneRegionTrack")
        expect_true(validObject(obj))
        expect_null(attr(obj, "biomart"))
    }
})
