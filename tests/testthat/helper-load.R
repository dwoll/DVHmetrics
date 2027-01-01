if (!exists("convertDVH", mode = "function")) {
    os_dir <- if (.Platform$OS.type == "windows") "../../R/windows" else "../../R/unix"
    for (f in c(list.files("../../R", pattern = "\\.R$", full.names = TRUE),
                list.files(os_dir, pattern = "\\.R$", full.names = TRUE))) {
        source(f)
    }
    load("../../data/dataMZ.rda")
}
