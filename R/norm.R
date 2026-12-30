# Self-contained molecular-weight lookup for the oxides used by CIPW.
get_mol_wt <- function(WR){

    mw <- c(
        H=1.008,
        C=12.01,
        O=15.999,
        Na=22.990,
        Mg=24.30,
        Al=26.982,
        Si=28.08,
        P=30.974,
        S=32.0,
        Cl=35.4,
        K=39.098,
        Ca=40.078,
        Ti=47.867,
        Mn=54.938,
        Fe=55.84,
        "F"=18.998
    )

    molecularWeight <- function(formula){
        ee <- strsplit(paste(formula," ",sep=""),"O")
        n <- as.numeric(gsub("[a-zA-Z]","",ee[[1]]))
        n[is.na(n)] <- 1
        if (length(n) == 1) n[2] <- 0
        atom <- gsub("[0-9 ]","",ee[[1]][1])
        z <- n[1]*mw[atom]+n[2]*mw["O"]
        z <- c(z,n)
        names(z) <- c("MW", "x.atoms", "x.oxygen")
        return(z)
    }

    oxides.simple <- c("SiO2","TiO2","Al2O3","Fe2O3","FeO","MnO","MgO",
                       "CaO","Na2O","K2O","H2O","CO2","P2O5","F","S")
    oxides <- c("SiO2","TiO2","Al2O3","Fe2O3","FeO","MnO","MgO","CaO",
                "Na2O","K2O","H2O.PLUS","CO2","P2O5","F","S")
    
    mol.wt <- sapply(oxides.simple,molecularWeight)
    colnames(mol.wt) <- oxides
    mol.wt
}

# Converts total iron (FeOT or FeOt) to FeO and Fe2O3, for those samples
# in which neither of the latter two is given. ferric = Fe3+/(Fe2+ + Fe3+)
split_FeOT <- function(dat,ferric=0){
    if (!is.numeric(ferric) || length(ferric)!=1 || is.na(ferric) ||
        ferric<0 || ferric>1){
        stop("Argument 'ferric' must be a number between 0 and 1.")
    }
    dat <- as.data.frame(dat)
    iFeOT <- which(toupper(colnames(dat))=='FEOT')
    if (length(iFeOT)>0){
        FeOT <- dat[[iFeOT[1]]]
        for (ox in c('FeO','Fe2O3')){
            if (is.null(dat[[ox]])) dat[[ox]] <- rep(NA_real_,nrow(dat))
        }
        MW <- get_mol_wt()['MW',]
        i <- which(is.na(dat$FeO) & is.na(dat$Fe2O3) & !is.na(FeOT))
        dat$FeO[i] <- FeOT[i]*(1-ferric)
        dat$Fe2O3[i] <- FeOT[i]*ferric*MW['Fe2O3']/(2*MW['FeO'])
    } else if (!any(c('FeO','Fe2O3') %in% colnames(dat))){
        warning('The data do not contain any iron (FeO, Fe2O3 or FeOT).')
    }
    dat
}

millications <- function(x){

    mol.wt <- get_mol_wt()

    x <- data.matrix(x)
    if(ncol(x)==1){
        x <- t(x)
    }
    oxides <- c("SiO2","TiO2","Al2O3","Fe2O3","FeO","MnO","MgO",
                "CaO","Na2O","K2O","H2O.PLUS","CO2","P2O5","F","S")
    oxides <- oxides[oxides%in%colnames(x)]
    ee <- sapply(1:nrow(x),function(f){
        z <- x[f,oxides]/mol.wt["MW",oxides]*mol.wt["x.atoms",oxides]*1000
        return(z)
    })
    milli <- t(ee)
    milli[is.na(milli)] <- 0
    rownames(milli) <- rownames(x)

    # Get ready names of atoms from the oxide names
    .atoms.from.formula <- function(ox){
        z <- gsub("[0-9]","",ox)                          # Remove numbers                        
        z <- sapply((strsplit(z,"O")),paste,collapse="")  # Remove oxygen's "O" and anything beyond
    return(z)
    }

    results <- milli[,oxides,drop=FALSE]
    ee <- paste(.atoms.from.formula(oxides),".m",sep="")
    i <- grep("^Fe.m$",ee)
    if(length(i)==2) ee[i] <- c("Fe3.m","Fe2.m")
    ee <- gsub("^Fet.m$","Fe.m",ee)
    colnames(results) <- ee

    invisible(milli)
}

#' @title CIPW norm
#' @description Cross-Iddings-Pirsson-Washington norm
#' @param wrdata a data frame with whole rock data
#' @param normsum logical. Recast the norm to 100\%?
#' @param cancrinite logical. Is cancrinite present?
#' @param spinel logical. Shall be spinel calculated for rocks with SiO\code{_2 < 45}\%?
#' @param complete.results logical. Remove rows with incomplete results?
#' @param ferric the fraction (between 0 and 1) of the total iron that is
#'     ferric. Only used for samples that specify their iron content as
#'     \code{FeOT} (or \code{FeOt}), without \code{FeO} or
#'     \code{Fe2O3}. The default value (0) treats all iron as FeO,
#'     so that no magnetite or hematite is formed.
#' @return a data frame with the inferred normative mineralogical composition.
#'     A negative leucite (\code{Lc}) content means that the rock is too
#'     undersaturated in silica for the norm to be calculated.
#' @references Janousek, V., Farrow, C.M. and Erban, V.,
#' 2006. Interpretation of whole-rock geochemical data in igneous
#' geochemistry: introducing Geochemical Data Toolkit
#' (GCDkit). Journal of Petrology, 47(6), pp.1255-1259.
#'
#' Hutchison, C.S., 1974. Laboratory handbook of petrographic
#' techniques (Vol. 527). New York: Wiley.
#' @author Vojtech Janousek
#' @examples
#' data(cath, package='GeoplotR')
#' norm <- CIPW(cath)
#' @export
CIPW <- function(wrdata,normsum=FALSE,cancrinite=FALSE,
                 spinel=FALSE,complete.results=FALSE,ferric=0){

    wrdata <- split_FeOT(wrdata,ferric=ferric)

    CIPW.main <- function(wrdata,normsum=FALSE,cancrinite=FALSE,spinel=FALSE){
        result.names <- c("Q","C","Or","Ab","An","Lc","Ne","Kp","Nc","Ac","Ns","Ks","Di","MgDi",
                          "FeDi","Wo","Hy","En","Fs","Ol","Fo","Fa","Dcs","Mt","Il","Hm","Tn","Pf",
                          "Ru","Ap","Fr","Py","Cc","Sp","MgSp","FeSp","Sum") 

        ######################################################################
        #                              Main function                         #
        ######################################################################
        CIPWnorm <- function(x,SiO2){ # x in moles, SiO2 in wt%
            names(x) <- c("si","ti","al","fe3","fe2","mn","mg","ca","na","k","H2O","co2","p","fl","s")
            x <- as.list(x)
            si <- x$si
            ti <- x$ti
            al <- x$al
            fe3 <- x$fe3
            fe2 <- x$fe2
            mn <- x$mn
            mg <- x$mg
            ca <- x$ca
            na <- x$na
            k <- x$k
            H2O <- x$H2O
            co2 <- x$co2
            p <- x$p
            fl <- x$fl
            s <- x$s

            fe2 <- fe2 + mn

            norm.names <- c("qtz","cor","ort","ab","an","lc","ne","kp","nc","ac","ns","ks","di",
                            "mgdi","fedi","wo","hy","en","fs","ol","fo","fa","cs","mt","il","hm",
                            "tn","pf","ru","ap","fr","pr","cc","sp","mgsp","fesp","mgr","fer","femg")
            y <- rep(0,length(norm.names))
            names(y) <- norm.names
            y <- as.list(y)

            if (ca >= 10 / 3 * p){
                y$ap <- p
                ca <- ca - y$ap * 10 / 3
            } else {
                y$ap <- 3/10 * ca
                p <- p - y$ap
                ca <- 0
            }

            if (fl >= 2 / 3 * y$ap & !is.na(fl)){
                fl <- fl - 2 / 3 * y$ap
            } else {
                fl <- 0
            }

            if (ca >= .5 * fl){
                y$fr <- .5 * fl
                ca <- ca - y$fr
            } else {
                y$fr <- ca
                fl <- fl - 2 * y$fr
                ca <- 0
            }

            if(!is.na(s)){
                if (fe2 >= .5 * s){
                    y$pr <- .5 * s
                    fe2 <- fe2 - y$pr
                } else {
                    y$pr <- fe2
                    s <- s - 2 * y$pr
                    fe2 <- 0
                }
            }

            if (cancrinite){
                y$nc <- min(co2,na)
                na <- na - y$nc
                co2 <- co2 - y$nc
            }

            if(!is.na(co2)){
                if (ca >= co2){
                    y$cc <- co2
                    ca <- ca - y$cc
                    co2 <- 0
                } else {
                    y$cc <- ca
                    co2 <- co2 - y$cc
                    ca <- 0
                }
            }

            if (fe2 >= ti){  
                y$il <- ti
                fe2 <- fe2 - y$il
                ti <- 0
            } else {
                y$il <- fe2
                ti <- ti - y$il
                fe2 <- 0
            }

            if (al >= k){  
                y$ort <- k
                al <- al - y$ort
                si <- si - 6 * y$ort
                k <- 0
            } else {
                y$ort <- al
                k <- k - y$ort
                si <- si - 6 * y$ort
                al <- 0
                y$ks <- k
                si <- si - y$ks
                k <- 0
            }

            if (al >= na){  
                y$ab <- na
                al <- al - y$ab
                si <- si - 6 * y$ab
                na <- 0
            } else {
                y$ab <- al
                na <- na - y$ab
                si <- si - 6 * y$ab
                al <- 0
            }

            if (na >= fe3){
                y$ac <- fe3
                na <- na - y$ac
                fe3 <- 0
                y$ns <- na
                si <- si - 4 * y$ac - y$ns
            } else {
                y$ac <- na
                fe3 <- fe3 - y$ac
                na <- 0
                si <- si - 4 * y$ac
            }

            if (al >= ca){  
                y$an <- ca
                al <- al - y$an
                ca <- 0
                si <- si - 2 * y$an
                y$cor <- al
                al <- 0
            } else {
                y$an <- al
                ca <- ca - y$an
                si <- si - 2 * y$an
                al <- 0
            }

            if (ca >= ti){
                y$tn <- ti
                ca <- ca - y$tn
                si <- si - y$tn
                ti <- 0
            } else {
                y$tn <- ca
                ti <- ti - y$tn
                ca <- 0
                y$ru <- ti
                si <- si - y$tn
                ti <- 0
            }

            if (fe3 >= fe2){
                y$mt <- fe2
                fe3 <- fe3 - y$mt
                fe2 <- 0
                y$hm <- fe3
                fe3 <- 0
            } else {
                y$mt <- fe3
                fe2 <- fe2 - y$mt
                fe3 <- 0
            }

            y$femg <- fe2 + mg
            if (y$femg > 0){ # otherwise zero
                y$fer <- fe2 / y$femg
                y$mgr <- mg / y$femg
            }

            if (spinel & SiO2 < 45){
                if (y$femg <= y$cor){
                    y$mgsp <- y$mgr * y$femg
                    y$fesp <- y$fer * y$femg
                    y$cor <- y$cor - y$femg
                    y$femg <- 0
                } else {
                    y$mgsp <- y$mgr * y$cor
                    y$fesp <- y$fer * y$cor
                    y$femg <- y$femg - y$cor
                    y$cor <- 0
                }
            }

            if (ca >= y$femg){
                y$di <- y$femg
                ca <- ca - y$femg
                y$wo <- ca
                si <- si - 2 * y$di - y$wo
                ca <- 0
            } else {
                y$di <- ca
                y$femg <- y$femg - ca
                y$hy <- y$femg
                si <- si - 2 * y$di - y$hy
            }

            if (si >= 0){
                y$qtz <- si
                w <- .Ende(y)
                return(w)
            } else {
                y$qtz <- 0
                d <- abs(si)
            }

            if (d <= y$hy / 2){
                y$ol <- d
                y$hy <- y$hy - 2 * d
                w <- .Ende(y)
                return(w)
            } else {
                y$ol <- y$hy / 2
                d <- d - y$hy / 2
                y$hy <- 0
            }

            if (d <= y$tn){
                y$tn <- y$tn - d
                y$pf <- d
                w <- .Ende(y)
                return(w)
            } else {
                y$pf <- y$tn
                d <- d - y$tn
                y$tn <- 0
            }

            if (d <= 4 * y$ab){
                y$ne <- d / 4
                y$ab <- y$ab - d / 4
                w <- .Ende(y)
                return(w)
            } else {
                y$ne <- y$ab
                d <- d - 4 * y$ab
                y$ab <- 0
            }


            if (d <= 2 * y$ort){
                y$lc <- d / 2
                y$ort <- y$ort - d / 2
                w <- .Ende(y)
                return(w)
            } else {
                y$lc <- y$ort
                d <- d - 2 * y$ort
                y$ort <- 0
            }

            if (d < y$wo / 2){
                y$cs <- d
                y$wo <- y$wo - 2 * d
                w <- .Ende(y)
                return(w)
            } else {
                y$cs <- y$wo / 2
                d <- d - y$wo / 2
                y$wo <- 0
            }

            if (d <= y$di){
                y$cs <- y$cs + d / 2
                y$ol <- y$ol + d / 2
                y$di <- y$di - d
                d <- 0
                y$kp <- 0
                w <- .Ende(y)
                return(w)
            } else {
                y$cs <- y$cs + y$di / 2
                y$ol <- y$ol + y$di / 2
                d <- d - y$di
                y$di <- 0
            }

            y$kp <- d / 2
            y$lc <- y$lc - d / 2
            w <- .Ende(y)
            return(w)
        }

        .Ende <- function(y){
            y$en <- y$mgr * y$hy
            y$fs <- y$fer * y$hy
            y$fo <- y$mgr * y$ol
            y$fa <- y$fer * y$ol
            y$mgdi <- y$mgr * y$di
            y$fedi <- y$fer * y$di

            w <- unlist(y)
            w <- w[1:36]

            # Molecular weights calculated
            CIPWweight <- c(60.08480,101.96128,556.66548,524.44902,278.21028,436.49588,284.10982,316.32628,
                            105.98874,462.01034,122.06374,154.28020,1,216.5534,248.09,116.16,1,100.39,
                            131.93,1,140.70,203.78,172.24,231.54,151.75,159.69,196.06,135.98,79.90,
                            336.21,78.08,119.98,100.09,1,142.27,173.81)
            names(CIPWweight) <- names(w)

            w <- w[1:length(CIPWweight)]*CIPWweight

            w[13] <- w[14]+w[15] # di = mgdi + fedi
            w[17] <- w[18]+w[19] # hy = en + fs
            w[20] <- w[21]+w[22] # ol = fo + fa
            w[34] <- w[35]+w[36] # sp = mgsp + fesp

            suma <- sum(w[-c(14,15,18,19,21,22,35,36)])

            # Recast to 100% anhydrous?
            if (normsum){
                w <- w*100/suma
                w[37] <- sum(w[-c(14,15,18,19,21,22,35,36)])
            } else {
                w[37] <- suma
            }
            return(w)
        }

        ######################################################################
        #                              Entry point                           #
        ######################################################################
        oxides <- c("SiO2","TiO2","Al2O3","Fe2O3","FeO","MnO","MgO","CaO",
                    "Na2O","K2O","H2O.PLUS","CO2","P2O5","F","S")

        # Add missing columns for majors
        ################################
        ns <- nrow(wrdata)
        samples <- rownames(wrdata)
        wrdata <- vapply(oxides,function(f){
            if(!any(colnames(wrdata)==f)){
                return(rep(NA_real_,ns))
            } else {
                return(as.numeric(wrdata[,f]))
            }
        },FUN.VALUE=numeric(ns))
        # vapply returns a vector if there is only one sample
        wrdata <- matrix(wrdata,nrow=ns,dimnames=list(samples,oxides))

        if(nrow(wrdata)==0){
            results <- matrix(numeric(0),nrow=0,ncol=length(result.names))
            colnames(results) <- result.names
            return(results)
        }

        MW <- get_mol_wt()[1,]

        results <- sapply(1:nrow(wrdata),function(fff){
            dataset <- wrdata[fff,oxides]/MW[oxides]
            dataset[is.na(dataset)] <- 0
            res <- try(CIPWnorm(dataset,SiO2=dataset["SiO2"]*MW["SiO2"]),silent=TRUE)
            if(!is.numeric(res)){
                message("Sample ",rownames(wrdata)[fff]," - Error in calculation")
                w <- rep(NA,length(result.names))
            } else {
                w <- res
            }
            return(w)
        },simplify=TRUE)

        results <- t(results)
        colnames(results) <- result.names
        rownames(results) <- rownames(wrdata)

        return(results)
    }

    results <- CIPW.main(wrdata,normsum=normsum,cancrinite=cancrinite,spinel=spinel)
    if(!complete.results){
        results <- results[,is.na(match(colnames(results),c("En","Fs","Fo","Fa","MgDi","FeDi"))),drop=FALSE]
        ee <- apply(results==0,2,sum,na.rm=TRUE)
        results <- results[,ee!=nrow(results),drop=FALSE]
        results <- results[!is.na(results[,"Sum"]),,drop=FALSE]
    }

    invisible(results)
}

#' @title Barth-Niggli's molecular norm
#' @description Calculates the cationic norm of Niggli (1948)
#' @param WR a data frame with whole rock data
#' @param ferric the fraction (between 0 and 1) of the total iron that is
#'     ferric. Only used for samples that specify their iron content as
#'     \code{FeOT} (or \code{FeOt}), without \code{FeO} or
#'     \code{Fe2O3}. The default value (0) treats all iron as FeO,
#'     so that no magnetite or hematite is formed.
#' @return a data frame with the inferred normative mineralogical
#'     composition, in which \code{wo}, \code{en} and \code{fs} are
#'     the composition of the pyroxenes (in \%), \code{fo} and
#'     \code{fa} are the composition of olivine (in \%), and
#'     \code{wol} is free wollastonite. If the silica deficit of
#'     extremely undersaturated rocks exceeds that which can be
#'     accommodated by the normative minerals, then \code{sum}
#'     exceeds 100\% by the remaining deficit.
#' @references Janousek, V., Farrow, C.M. and Erban, V.,
#' 2006. Interpretation of whole-rock geochemical data in igneous
#' geochemistry: introducing Geochemical Data Toolkit
#' (GCDkit). Journal of Petrology, 47(6), pp.1255-1259.
#'
#' Niggli P (1948) Gesteine und Minerallagerstatten. Birkhauser, Basel, p. 1-540
#' @author Vojtech Janousek
#' @examples
#' data(cath, package='GeoplotR')
#' norm  <-  Catanorm(cath)
#' @export
Catanorm <- function(WR,ferric=0){
    WR <- split_FeOT(WR,ferric=ferric)
    result.names <- c("qtz","cor","ort","plg","ab","an","lc",
                      "ne","kp","ac","ns","ks","hy","di","wo",
                      "en","fs","ol","fo","fa","cs","mt","hm",
                      "il","tn","pf","ru","ap","fr","pr","cc","wol","sum")

    ######################################################################
    #                  Main function
    ######################################################################
    Catanorm.main <- function(x){
        names(x) <- c("si","ti","al","fe3","fe2","mn","mg","ca","na","k","co2","p","fl","s")
        x <- as.list(x)
        si <- x$si
        ti <- x$ti
        al <- x$al
        fe3 <- x$fe3
        fe2 <- x$fe2
        mn <- x$mn
        mg <- x$mg
        ca <- x$ca
        na <- x$na
        k <- x$k
        co2 <- x$co2
        p <- x$p
        fl <- x$fl
        s <- x$s

        norm.names <- c("qtz","cor","ort","plg","ab","an","lc",
                      "ne","kp","ac","ns","ks","hy","di","wo",
                      "en","fs","ol","fo","fa","cs","mt","hm",
                      "il","tn","pf","ru","ap","fr","pr","cc","wol","mgr")
        y <- rep(0,length(norm.names))
        names(y) <- norm.names
        y <- as.list(y)
        
        fe2 <- fe2 + mn
        y$cc <- 2 * co2
        ca <- ca - co2

        if (p < 3 * fl){
            y$ap <- 3 * p; ca <- ca - 1.667 * p; fl <- fl - .33 * p
        }else{
            y$ap <- 2.667 * p + fl; ca <- ca - 1.667 * p; fl <- 0
        }

        y$fr <- 1.5 * fl; ca <- ca - fl / 2; fl <- 0
        y$pr <- 1.5 * s; fe2 <- fe2 - s / 2

        if (ti <= fe2){
            y$il <- 2 * ti; fe2 <- fe2 - ti; ti <- 0
        }else{
            y$il <- 2 * fe2; ti <- ti - fe2; fe2 <- 0
        }

        if (k <= al){
            y$ort <- 5 * k; al <- al - k; si <- si - 3 * k; k <- 0
        }else{
            y$ort <- 5 * al; k <- k - al; si <- si - 3 * al; al <- 0
        }

        y$ks <- 1.5 * k; si <- si - .5 * k; k <- 0

        if (na <= al){
            y$ab <- 5 * na; al <- al - na; si <- si - 3 * na; na <- 0
        }else{
            y$ab <- 5 * al; na <- na - al; si <- si - 3 * al; al <- 0
        }

        if (na <= fe3){
            y$ac <- 4 * na; fe3 <- fe3 - na; si <- si - 2 * na; na <- 0
        }else{
            y$ac <- 4 * fe3; na <- na - fe3; si <- si - 2 * fe3; fe3 <- 0
        }

        y$ns <- 1.5 * na; si <- si - .5 * na; na <- 0

        if (ca <= .5 * al){
            y$an <- 5 * ca; al <- al - 2 * ca; si <- si - 2 * ca; ca <- 0
        }else{
            y$an <- 2.5 * al; ca <- ca - .5 * al; si <- si - al; al <- 0
        }

        if (ti <= ca){
            y$tn <- 3 * ti; ca <- ca - ti; si <- si - ti; ti <- 0
        }else{
            y$tn <- 3 * ca; ti <- ti - ca; si <- si - ca; ca <- 0
        }

        y$ru <- ti; ti <- 0
        y$cor <- al; al <- 0

        if (fe3 <= 2 * fe2){
            y$mt <- 1.5 * fe3; fe2 <- fe2 - fe3 / 2; fe3 <- 0
        }else{
            y$mt <- 3 * fe2; fe3 <- fe3 - 2 * fe2; fe2 <- 0
        }

        y$hm <- fe3; fe3 <- 0
        y$wo <- 2 * ca; si <- si - ca; ca <- 0
        y$en <- 2 * mg; si <- si - mg; mg <- 0
        y$fs <- 2 * fe2; si <- si - fe2; fe2 <- 0
        y$hy <- y$en + y$fs
        y$mgr <- 100 * y$en / (y$en + y$fs)

        if (y$hy < y$wo){
            y$di <- 2 * y$hy; y$wo <- y$wo - y$hy; y$hy <- 0
        }else{
            y$di <- 2 * y$wo; y$hy <- y$hy - y$wo; y$wo <- 0
        }

        if (si >= 0){    y$qtz <- si
            w <- .Ende(y)
            return(w)
        }
        y$qtz <- -si

        if (y$hy >= 4 * y$qtz){
            y$ol <- 3 * y$qtz; y$hy <- y$hy - 4 * y$qtz; y$qtz <- 0
            w <- .Ende(y)
            return(w)
        }else{
            y$ol <- 3 / 4 * y$hy; y$qtz <- y$qtz - 1 / 4 * y$hy; y$hy <- 0
        }

        if (y$tn >= 3 * y$qtz){
            y$pf <- 2 * y$qtz; y$tn <- y$tn - 3 * y$qtz; y$qtz <- 0
            w <- .Ende(y)
            return(w)
        }else{
            y$pf <- .667 * y$tn; y$qtz <- y$qtz - 1 / 3 * y$tn; y$tn <- 0
        }

        if (y$ab >= 2.5 * y$qtz){
            y$ne <- 1.5 * y$qtz; y$ab <- y$ab - 2.5 * y$qtz; y$qtz <- 0
            w <- .Ende(y)
            return(w)
        }else{
            y$ne <- .6 * y$ab; y$qtz <- y$qtz - .4 * y$ab; y$ab <- 0
        }

        if (y$ort >= 5 * y$qtz){
            y$lc <- 4 * y$qtz; y$ort <- y$ort - 5 * y$qtz; y$qtz <- 0
            w <- .Ende(y)
            return(w)
        }else{
            y$lc <- .8 * y$ort; y$qtz <- y$qtz - .2 * y$ort; y$ort <- 0
        }

        if (y$lc >= 4 * y$qtz){
            y$kp <- 3 * y$qtz; y$lc <- y$lc - 4 * y$qtz; y$qtz <- 0
            w <- .Ende(y)
            return(w)
        }else{
            y$kp <- .75 * y$lc; y$qtz <- y$qtz - .25 * y$lc; y$lc <- 0
        }

        if (y$wo >= 4 * y$qtz){
            y$cs <- 3 * y$qtz; y$wo <- y$wo - 4 * y$qtz; y$qtz <- 0
            w <- .Ende(y)
            return(w)
        }else{
            y$cs <- .75 * y$wo; y$qtz <- y$qtz - .25 * y$wo; y$wo <- 0
        }

        if (y$di >= 4 * y$qtz){
            y$cs <- y$cs + 1.5 * y$qtz; y$ol <- y$ol + 1.5 * y$qtz; y$di <- y$di - 4 * y$qtz; y$qtz <- 0
            w <- .Ende(y)
            return(w)
        }else{
            y$cs <- y$cs + .375 * y$di; y$ol <- y$ol + .375 * y$di; y$qtz <- y$qtz - .25 * y$di; y$di <- 0; y$qtz <- 0
            w <- .Ende(y)
            return(w)
        }
    }

    .Ende <- function(y){
        y$wol <- y$wo # free wollastonite, before y$wo is reused for pyroxene
        if(y$di>0){
            y$en <- y$mgr/2
            y$fs <- 50 - y$en
            y$wo <- 50.00
        }else{
            y$en <- 0
            y$fs <- 0
            y$wo <- 0
        }
        if(y$ol>0){
            y$fo <- y$mgr
            y$fa <- 100 - y$fo
        }else{
            y$fo <- 0
            y$fa <- 0
        }

        y$plg <- y$ab+y$an

        w <- unlist(y)
        w <- w[1:32]
        # skip ab and an (in plg), and the pyroxene and olivine compositions
        suma <- sum(w[-c(5,6,15,16,17,19,20)])
        return(c(w,sum=suma))
    }


    ######################################################################
    #                   Entry point
    ######################################################################
    oxides <- c("SiO2","TiO2","Al2O3","Fe2O3","FeO","MnO",
              "MgO","CaO","Na2O","K2O","CO2","P2O5","F","S")

    milli <- millications(WR)
    missing.oxides <- oxides[!oxides %in% colnames(milli)]
    if(length(missing.oxides) > 0){
        zeros <- matrix(0,nrow=nrow(milli),ncol=length(missing.oxides),
                        dimnames=list(NULL,missing.oxides))
        milli <- cbind(milli,zeros)
    }
    milli <- milli[,oxides,drop=FALSE]

    results <- sapply(1:nrow(WR),function(fff){
    
        suma <- sum(milli[fff,oxides],na.rm=TRUE)
        suma <- 100/suma
        wrdata <- milli[fff,oxides]*suma
        wrdata[is.na(wrdata)] <- 0
        res <- try(Catanorm.main(wrdata),silent=TRUE)
        if(!is.numeric(res)){
            w <- rep(NA,length(result.names))
        }else{
            w <- res
        }
        return(w)
    },simplify=TRUE)
    
    results <- t(results)
    colnames(results) <- result.names
    rownames(results) <- rownames(WR)
    
    good <- which(results[,"sum"]!=0) # skips NA
    results <- results[good,,drop=FALSE]
    ee <- apply(results==0,2,sum,na.rm=TRUE)
    results <- results[,ee!=nrow(results),drop=FALSE]
        
    if(nrow(results)<nrow(WR)){
        message("Not calculated: ",
                paste(setdiff(rownames(WR),rownames(results)),collapse=", "))
    }

    invisible(results)
}