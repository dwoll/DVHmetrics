## we need ... because getMetric() will also pass parameters
## intended for other functions through ...
getEUD <-
function(x, EUDa, EUDfd=NULL, EUDab=NULL, ...) {
    if("EUDfn" %in% names(list(...))) {
        warning("'EUDfn' is ignored; use 'EUDfd' (fraction dose) instead")
    }

    UseMethod("getEUD")
}

getEUD.DVHs <-
function(x, EUDa, EUDfd=NULL, EUDab=NULL, ...) {
    if(length(EUDa) > 1L) {
		warning("Will only use EUDa=", EUDa[1])
		EUDa <- EUDa[1]
	}

    if(isTRUE(all.equal(EUDa, 0))) {
		warning("'EUDa' must not be zero")
		return(NA_real_)
	}

    hasEQD2 <- !is.null(EUDfd) && !is.null(EUDab)

    ## special cases
	gEUD <- if(isTRUE(all.equal(EUDa, 1)) && !hasEQD2) {
		getMetric(x, "DMEAN")$DMEAN
	} else if(is.infinite(EUDa) && (EUDa > 0)) {  # +Inf
		dmax <- getMetric(x, "DMAX")$DMAX
        if(hasEQD2 && isTRUE(dmax > 0)) {
            getEQD2(D=dmax, fd=EUDfd, ab=EUDab)$EQD2
        } else {
            dmax
        }
	} else if(is.infinite(EUDa) && (EUDa < 0)) {  # -Inf
		dmin <- getMetric(x, "DMIN")$DMIN
        if(hasEQD2 && isTRUE(dmin > 0)) {
            getEQD2(D=dmin, fd=EUDfd, ab=EUDab)$EQD2
        } else {
            dmin
        }
	} else {
        ## get differential DVH
        xD <- convertDVH(x, toType="differential", toDoseUnit="asis", perDose=FALSE)

        ## convert dose to EQD2 if possible
        ## check if absolute volume is available
        ## else use relative volume
        if(!all(is.na(xD$dvhDiff[ , "volume"]))) {
            structVol <- xD$structVol
            volume    <- xD$dvhDiff[ , "volume"]
        } else {
            structVol <- 100
            volume    <- xD$dvhDiff[ , "volumeRel"]
        }

        dose   <- if(hasEQD2) {
            getEQD2(D=xD$dvhDiff[ , "dose"], fd=EUDfd, ab=EUDab)$EQD2
        } else {
            xD$dvhDiff[ , "dose"]
        }

        volume <- volume[volume >= 0]
        dose   <- dose[volume >= 0]

        ## numerically unstable with large dose (in cGy) and EUDa
        # volDose <- (volume / xD$structVol) * (dose^EUDa)
        # wtMean  <- sum(volDose[volume > 0], na.rm=TRUE)
        # wtMean  <- weighted.mean(dose^EUDa, w=volume, na.rm=TRUE)
        # geud    <- wtMean^(1/EUDa)
        ## rescale dose first, then scale back weighted mean
        ## https://stackoverflow.com/a/47296640/484139
        maxVal <- if(EUDa > 0) {
            max((volume/structVol)^(1/EUDa) * dose)
        } else if(EUDa < 0) { # avoid 1 / 0^EUDa problem
            max(dose)
        } else {
        	stop("EUDa must not be 0")
        }

        doseScale <- dose / maxVal
        wtMean    <- weighted.mean(doseScale^EUDa, w=volume, na.rm=TRUE)
        geud      <- maxVal * wtMean^(1/EUDa)
        if(!is.finite(geud)) {
    		warning("Numerical problems encountered, NA returned")
    		geud <- NA_real_
    	}

        geud
	}

    data.frame(EUD=gEUD,
               patID=x$patID,
               structure=x$structure,
               stringsAsFactors=FALSE)
}

getEUD.DVHLst <-
function(x, EUDa, EUDfd=NULL, EUDab=NULL, ...) {
    EUDl  <- Map(getEUD, x,
                 EUDa=list(EUDa), EUDfd=list(EUDfd), EUDab=list(EUDab))
    EUDdf <- do.call("rbind", EUDl)
    rownames(EUDdf) <- NULL
    EUDdf
}

getEUD.DVHLstLst <-
function(x, EUDa, EUDfd=NULL, EUDab=NULL, ...) {
    EUDl  <- Map(getEUD, x,
                 EUDa=list(EUDa), EUDfd=list(EUDfd), EUDab=list(EUDab))
    EUDdf <- do.call("rbind", EUDl)
    rownames(EUDdf) <- NULL
    EUDdf
}
