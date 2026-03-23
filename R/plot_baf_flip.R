#' plot_baf_flip function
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
#' plot_baf_flip(param1, param2)
#' @export

plot_baf_flip = function(pcf.input, tmp.seg, tmp.chr, plot.path=NULL){
    if(!is.null(plot.path)){
        plot(-1, -1, xlim=c(pcf.input$pos[1], pcf.input$pos[nrow(pcf.input)]), ylim=c(0,1), yaxt='n', xlab='', 
            ylab="BAF", xaxs='i', yaxs='i', main=tmp.chr)
        abline(h=0.5, col="grey70", lwd=3)
        if(nrow(tmp.seg)>1){
            bp.x = (pcf.input$pos[tmp.seg$b[1:(nrow(tmp.seg)-1)]] +
                pcf.input$pos[tmp.seg$a[2:(nrow(tmp.seg))]])/2
            abline(v=bp.x, col="red", lwd=2)
        }
        points(pcf.input$pos, pcf.input$baf, pch=16, col="blue", cex=1)
    }
}


