#' @title training data
#' @description MOIB, OIB and IAB training set from Vermeesch (2006)
#' @name training
#' @docType data
#' @keywords data
#' @references Vermeesch, P., 2006, Tectonic discrimination diagrams
#'     revisited: Geochemistry, Geophysics, and Geosystems, 7, Q06017,
#'     doi:10.1029/2005GC001092
#' @examples
#' data(training,package='GeoplotR')
#' TiZrY(wtpct2ppm(training[,'TiO2'],'TiO2'),training[,'Zr'],Y=training[,'Y'])
NULL

#' @title test data
#' @description MOIB, OIB and IAB test set from Vermeesch (2006)
#' @name test
#' @docType data
#' @keywords data
#' @references Vermeesch, P., 2006, Tectonic discrimination diagrams
#'     revisited: Geochemistry, Geophysics, and Geosystems, 7, Q06017,
#'     doi:10.1029/2005GC001092
#' @examples
#' data(test,package='GeoplotR')
#' TiZrY(wtpct2ppm(test[,'TiO2'],'TiO2'),test[,'Zr'],test[,'Y'])
NULL

#' @title A-F-M data
#' @description Calc-alkaline and tholeiitic data from the Cascade
#'     Mountains and Iceland
#' @name cath
#' @docType data
#' @keywords data
#' @references Vermeesch, P. and Pease, V. A genetic classification of
#'     the tholeiitic and calc-alkaline magma series, Geochemical
#'     Perspective Letters, 19, 1-6, doi:10.7185/geochemlet.2125.
#' @examples
#' data(cath,package='GeoplotR')
#' ca <- cath[cath$affinity=='ca',]
#' a <- cath[,'Na2O']+cath[,'K2O']
#' f <- cath[,'FeOT']
#' m <- cath[,'MgO']
#' AFM(a,f,m,pch=16,col=cath$affinity)
#' legend('topleft',legend=c('Cascades','Iceland'),pch=16,col=c(1,2))
NULL

#' @title TTG data
#' @description Compilation of 153 tonalite-trondhjemite-granodiorite
#'     major element compositions extracted from the database of Moyen
#'     (2011)
#' @name TTG
#' @docType data
#' @keywords data
#' @references Moyen, J. F., 2011. The composite Archaean grey
#'     gneisses: Petrological significance, and evidence for a
#'     non-unique tectonic setting for Archaean crustal growth,
#'     Lithos, 123, 21-36.
#' @examples
#' data(TTG,package='GeoplotR')
#' norm <- CIPW(TTG)
#' AnAbOr(An=norm[,'An'],Ab=norm[,'Ab'],Or=norm[,'Or'])
NULL
