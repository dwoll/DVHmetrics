test_that("convertDVH converts dvhDiff when changing dose units", {
    x_s <- dataMZ[[1]][["HEART"]]
    xd_s <- convertDVH(x_s, toType = "differential", perDose = TRUE)

    ## single DVHs object works without explicit interp
    xd_cgy <- convertDVH(xd_s, toDoseUnit = "CGY")
    expect_equal(xd_cgy$doseUnit, "CGY")
    expect_equal(xd_cgy$dvh[, "dose"], 100 * xd_s$dvh[, "dose"])
    expect_equal(xd_cgy$dvhDiff[, "dose"], 100 * xd_s$dvhDiff[, "dose"])
    expect_equal(xd_cgy$dvhDiff[, "volume"], xd_s$dvhDiff[, "volume"] / 100)
    expect_equal(xd_cgy$dvhDiff[, "volumeRel"], xd_s$dvhDiff[, "volumeRel"] / 100)

    ## round-trip back to GY and cumulative preserves volumes
    xd_gy <- convertDVH(xd_cgy, toDoseUnit = "GY")
    expect_equal(xd_gy$dvhDiff[, "dose"], xd_s$dvhDiff[, "dose"])
    expect_equal(xd_gy$dvhDiff[, "volume"], xd_s$dvhDiff[, "volume"])
    expect_equal(xd_gy$dvhDiff[, "volumeRel"], xd_s$dvhDiff[, "volumeRel"])

    xc_gy <- convertDVH(xd_gy, toType = "cumulative", perDose = TRUE)
    expect_equal(unname(xc_gy$dvh[1, "volumeRel"]), 100, tolerance = 1e-6)
    expect_equal(unname(xc_gy$dvh[1, "volume"]), x_s$structVol, tolerance = 1e-2)

    ## DVHLstLst conversion from CGY to GY converts dvhDiff
    xd_all_cgy <- convertDVH(convertDVH(dataMZ, toType = "differential"), toDoseUnit = "CGY")
    xd_all_gy <- convertDVH(xd_all_cgy, toDoseUnit = "GY")
    expect_equal(
        xd_all_gy[[1]][["HEART"]]$dvhDiff[, "dose"],
        xd_all_cgy[[1]][["HEART"]]$dvhDiff[, "dose"] / 100
    )
    expect_equal(
        xd_all_gy[[1]][["HEART"]]$dvhDiff[, "volume"],
        xd_all_cgy[[1]][["HEART"]]$dvhDiff[, "volume"] * 100
    )

    ## perDose = FALSE keeps differential bin volumes unscaled
    xd_npd <- convertDVH(x_s, toType = "differential", perDose = FALSE)
    xd_npd_cgy <- convertDVH(xd_npd, toDoseUnit = "CGY", perDose = FALSE)
    expect_equal(xd_npd_cgy$dvhDiff[, "dose"], 100 * xd_npd$dvhDiff[, "dose"])
    expect_equal(xd_npd_cgy$dvhDiff[, "volume"], xd_npd$dvhDiff[, "volume"])
    expect_equal(xd_npd_cgy$dvhDiff[, "volumeRel"], xd_npd$dvhDiff[, "volumeRel"])

    ## combined toDoseUnit and interp interpolates in target dose unit
    xd_lin <- convertDVH(xd_s, toDoseUnit = "CGY", interp = "linear", nodes = 101L)
    expect_equal(nrow(xd_lin$dvh), 101L)
    expect_equal(nrow(xd_lin$dvhDiff), 101L)
    expect_equal(max(xd_lin$dvh[, "dose"]), 100 * max(xd_s$dvh[, "dose"]))

    ## combined toType="differential" and toDoseUnit converts both dvh and dvhDiff
    x_diff_cgy <- convertDVH(x_s, toType = "differential", toDoseUnit = "CGY")
    expect_equal(x_diff_cgy$dvh[, "dose"], 100 * x_s$dvh[, "dose"])
    expect_equal(x_diff_cgy$dvhDiff[, "dose"], 100 * xd_s$dvhDiff[, "dose"])
    expect_equal(x_diff_cgy$dvhDiff[, "volume"], xd_s$dvhDiff[, "volume"] / 100)

    ## converting to the same unit leaves values unchanged
    x_diff_same <- convertDVH(x_s, toType = "differential", toDoseUnit = "GY")
    expect_equal(x_diff_same$dvhDiff[, "dose"], xd_s$dvhDiff[, "dose"])
})

test_that("getNTCP and getEUD respond to EUDfd and EUDab and warn on EUDfn", {
    x_s <- dataMZ[[1]][["HEART"]]

    for (tp in c("probit", "logit", "poisson")) {
        n_base <- getNTCP(x_s, NTCPtd50 = 48, NTCPm = 0.6, NTCPn = 0.5,
                          EUDa = 5, NTCPtype = tp)$NTCP
        n_4_8  <- getNTCP(x_s, NTCPtd50 = 48, NTCPm = 0.6, NTCPn = 0.5,
                          EUDa = 5, EUDfd = 4, EUDab = 8, NTCPtype = tp)$NTCP
        n_4_3  <- getNTCP(x_s, NTCPtd50 = 48, NTCPm = 0.6, NTCPn = 0.5,
                          EUDa = 5, EUDfd = 4, EUDab = 3, NTCPtype = tp)$NTCP
        expect_false(isTRUE(all.equal(n_base, n_4_8)))
        expect_false(isTRUE(all.equal(n_4_8, n_4_3)))
    }

    ## special case EUDa = 1 (NTCPn = 1) matches exact EQD2 volume-weighted mean
    xd_s <- convertDVH(x_s, toType = "differential", perDose = FALSE)
    eqd2_doses <- xd_s$dvhDiff[, "dose"] * (4 + 8) / (2 + 8)
    expected_eud1 <- weighted.mean(eqd2_doses, w = xd_s$dvhDiff[, "volume"])
    expected_ntcp1 <- pnorm((expected_eud1 - 48) / (0.6 * 48))
    expect_equal(getEUD(x_s, EUDa = 1, EUDfd = 4, EUDab = 8)$EUD, expected_eud1)
    expect_equal(getNTCP(x_s, NTCPtd50 = 48, NTCPm = 0.6, NTCPn = 1,
                         EUDfd = 4, EUDab = 8)$NTCP, expected_ntcp1)

    ## special cases EUDa = Inf and -Inf match exact EQD2 values
    expect_equal(getEUD(x_s, EUDa = Inf, EUDfd = 4, EUDab = 8)$EUD,
                 x_s$doseMax * (4 + 8) / (2 + 8))
    expect_equal(getEUD(x_s, EUDa = -Inf, EUDfd = 4, EUDab = 8)$EUD,
                 x_s$doseMin * (4 + 8) / (2 + 8))

    ## zero-dose structure (doseMin == 0) handles EUDa = -Inf and EUDa = 1 cleanly
    x_zero <- dataMZ[[2]][["HEART"]]
    expect_equal(x_zero$doseMin, 0)
    expect_equal(getEUD(x_zero, EUDa = -Inf, EUDfd = 4, EUDab = 8)$EUD, 0)
    xd_z <- convertDVH(x_zero, toType = "differential", perDose = FALSE)
    expected_eud1_z <- weighted.mean(xd_z$dvhDiff[, "dose"] * (4 + 8) / (2 + 8),
                                     w = xd_z$dvhDiff[, "volume"])
    expect_equal(getEUD(x_zero, EUDa = 1, EUDfd = 4, EUDab = 8)$EUD, expected_eud1_z)

    ## deprecated EUDfn argument warns clearly
    expect_warning(
        getNTCP(x_s, NTCPtd50 = 48, NTCPm = 0.6, NTCPn = 0.5,
                EUDa = 5, EUDfn = 4, EUDab = 8),
        "EUDfn"
    )
    expect_warning(
        getTCP(x_s, TCPtcd50 = 48, TCPm = 0.6, TCPn = 0.5,
               EUDa = 5, EUDfn = 4, EUDab = 8),
        "EUDfn"
    )
    expect_warning(
        getEUD(x_s, EUDa = 5, EUDfn = 4, EUDab = 8),
        "EUDfn"
    )
})
