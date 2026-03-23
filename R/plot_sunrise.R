#' plot_sunrise function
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
#' plot_sunrise(param1, param2)
#' @export

plot_sunrise = function(file.name, cancan.res, samp.name, hg, psi.range=c(1, 7), rho.range=c(0.1, 1), 
    mark.subclonal.segments=T, heatmap.color="blue.to.yellow", tmp.plot.dir="", seg.path, chr.vec=1:22){	 
    ## Define plot layout matrix
    layout.params = define_layout_params(TRUE, mark.subclonal.segments, iterations=1)
    hg = hg[hg$chr %in% chr.vec, ]
    ## Start plotting
    scale.factor = 500
    png(file.name, width=15*scale.factor, height=sum(layout.params[["height.vec"]])*scale.factor)
    layout(layout.params[["layout.mat"]], heights=layout.params[["height.vec"]], widths=layout.params[["width.vec"]])
    par(mar=c(5,30,5,10), oma=c(0,0,0,0))
    plot(1,1, type='n', xlim=c(0,2), ylim=c(0,2), xaxt='n', yaxt='n', xlab='', ylab='', 
        main='', bty='n') 
    text(1,1,labels=samp.name, cex=25, font=2)
    ## Plot different versions
    par(mar=c(10,30,0,10))
    plot_segmentation_track(seg.path, hg, chr.vec=chr.vec)
    plot_chr_seg(cancan.res, hg)
    plot_subclonality_track(cancan.res, hg, min.pval=-20, thresh.pval=0.01)
    make_sunrise(cancan.res, only.total.sunrise=F, plot_confidence=T, heatmap.color=heatmap.color)
    dev.off()
}

