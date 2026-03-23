#' plot_info_track function
#'
#' Description of function
#'
#' Describe what the function does.
#'
#' @param param1 Describe parameter 1
#' @param param2 Describe parameter 2
#'
#' @return Describe return value
#' @examples
#' plot_info_track(param1, param2)
#' @export

plot_info_track = function(cancan.res){
    par(mar=c(20,15,10,10))
    res = cancan.res
    plot(1,1,'n', xlim=c(0,2), ylim=c(0,9.5), xaxt='n', yaxt='n', xlab='', 
        ylab='', xaxs='i', yaxs='i', main="", bty="n")
    title("Overview:", adj=0.5, cex.main=7.5, font=2, col.main="grey60")
    rect(0,0,2,9.5, border=NULL, col="grey95")
    text(x=0.2, y=9, pos=4, labels=paste( "Ploidy:", round(res[["ploidy"]], 2)), cex=7.5, col="grey40", font=2)
    text(x=0.2, y=8.5, pos=4, labels=paste( "Purity:", round(res[["purity"]], 2)), cex=7.5, col="grey40", font=2)
}

