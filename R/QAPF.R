#' @title QAPF diagram
#' @name QAPF
#' @rdname QAPF
#' @description Streckeisen (1967)'s Quartz - Alkali feldspar -
#'     Plagioclase feldspar diagram for classification of felsic and
#'     intermediate plutonic rocks.
#' @param Q quartz (\%)
#' @param A alkali feldspar (\%)
#' @param P plagioclase feldspar (\%)
#' @param F feldspathoid (\%). If omitted from \code{QAPF}, assumed to
#'     be zero.
#' @param volcanic logical. If \code{TRUE}, uses the volcanic
#'     classification of Le Maitre et al. (2004).
#' @param pch plot character. See \code{?par} for details.
#' @param bg fill colour of the plot symbols.
#' @param show.labels logical. If \code{TRUE}, labels the
#'     discrimination fields on the plot.
#' @param short use short labels when using the additional argument
#'     \code{show.labels=TRUE}.
#' @param ... additional arguments to the generic \code{points}
#'     function, may include the logical argument \code{show.labels}
#'     which labels the fields in the diagram.
#' @references Streckeisen, A., 1967, Classification and nomenclature
#'     of igneous rocks.  Nues Jarbuch fur Mineralogie Abhandlungen,
#'     v. 107, p. 144-240.
#'
#' Le Maitre, R. W., Streckeisen, A., Zanettin, B., Bas, M. J. L.,
#' Bonin, B., and Bateman, P., 2004, Igneous Rocks: A Classification
#' and Glossary of Terms: Cambridge University Press.
#' @examples
#'    out <- QAPF(Q=c(50,40,0,0,80,60),
#'                A=c(10,20,50,0,0,20),
#'                P=c(40,40,50,20,20,20),
#'                F=c(0,0,0,80,0,0))
#' @return a vector with rock names, or \code{NA} for incomplete samples.
#' @export
QAPF <- function(Q=NULL,A=NULL,P=NULL,F=NULL,volcanic=FALSE,
                 pch=21,bg=NULL,show.labels=TRUE,short=TRUE,...){
    diamondplot(labels=c('A','Q','P','F'))
    if (volcanic) graphics::lines(c(0,0.65),c(0,0))
    else graphics::lines(c(0,1),c(0,0))
    n <- max(length(Q),length(A),length(P),length(F))
    if (is.null(Q)) Q <- rep(0,n)
    if (is.null(F)) F <- rep(0,n)
    if (n>0 & !is.null(bg)) bg <- rep_len(bg,n)
    if (n>0) pch <- rep_len(pch,n)
    out <- rep(NA,n)
    good <- !(is.na(Q) | is.na(A) | is.na(P) | is.na(F))
    top <- (good & Q>=0 & F==0)
    if (volcanic){
        topjson <- .QAP_volcanic
        bottomjson <- .FAP_volcanic
        # the following lines merge the BA fields of QAP and FAP
        bottomjson$labels[['BA']] <- NULL
        tol <- 1e-8 # so that samples on the edges belong to the BA field
        FAPBA <- (good & F>0 & A+P>0 &
                  P>=(0.65-tol)*(A+P) & F<=(0.1+tol)*(F+A+P))
        out[FAPBA] <- "basalt/andesite"
        if (is.null(bg)) col <- which(topjson$labels %in% "basalt/andesite")+1
        else col <- bg[FAPBA]
        graphics::points(xyz2xy(cbind(F,A,P)[FAPBA,,drop=FALSE],neg=TRUE),
                         pch=pch[FAPBA],bg=col,...)
        bottom <- (good & F>0 & !FAPBA)
    } else {
        topjson <- .QAP
        bottomjson <- .FAP
        bottom <- (good & F>0)
    }
    out[top] <- xyzplot(json=topjson,X=Q[top],Y=A[top],Z=P[top],
                        pch=pch[top],bg=bg[top],short=short,
                        show.labels=show.labels,add=TRUE,
                        buffered=TRUE,...)
    out[bottom] <- xyzplot(json=bottomjson,X=F[bottom],Y=A[bottom],Z=P[bottom],
                           pch=pch[bottom],bg=bg[bottom],short=short,
                           show.labels=show.labels,
                           add=TRUE,neg=TRUE,buffered=TRUE,...)
    invisible(out)
}
#' @rdname QAPF
#' @export
QAP <- function(Q=NULL,A=NULL,P=NULL,volcanic=FALSE,
                pch=21,bg=NULL,show.labels=TRUE,short=TRUE,...){
    if (volcanic) json <- .QAP_volcanic
    else json <- .QAP
    invisible(xyzplot(json=json,X=Q,Y=A,Z=P,pch=pch,bg=bg,
                      short=short,show.labels=show.labels,...))
}
#' @rdname QAPF
#' @export
FAP <- function(F=NULL,A=NULL,P=NULL,volcanic=FALSE,
                pch=21,bg=NULL,show.labels=TRUE,short=TRUE,...){
    if (volcanic) json <- .FAP_volcanic
    else json <- .FAP
    invisible(xyzplot(json=json,X=F,Y=A,Z=P,pch=pch,bg=bg,
                      short=short,show.labels=show.labels,...))
}
