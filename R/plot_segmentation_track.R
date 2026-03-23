#' plot_segmentation_track function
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
#' plot_segmentation_track(param1, param2)
#' @export

plot_segmentation_track = function(seg.path, hg, chr.vec=1:22){
    seg.list = readRDS(seg.path)
    #cr = seg.list[["cr"]]
    cr = convert_glob_pos(seg.list[["cr"]], hg)
    #baf = seg.list[["baf"]]
    baf = convert_glob_pos(seg.list[["baf"]], hg)
    seg = convert_glob_seg(seg.list[["comb.seg"]], hg)
    chr.bound = get_glob_chrom_bound(hg, chr.vec=chr.vec)
    #   Plot copy ratio:
    xlim = c(0, get_glob_max_x(hg, chr.vec=chr.vec))
    ylim = c(-2, max(cr$cr, na.rm=T))
    plot(1,1,'n', xlim=xlim, ylim=ylim, xaxt='n', yaxt='n', xlab='', 
                ylab="", xaxs='i', yaxs='i', main="")
    abline(v=get_glob_chrom_bound(hg, chr.vec=chr.vec), col='grey70', lwd=5)
    axis(2, col.tick='grey80', col.axis='grey60', cex.axis=5, las=1, lwd.tick=5)
    axis(2, at=mean(ylim), labels="Copy ratio (log2)", col.axis="grey60", tick=F, line=10, font=2, cex.axis=7.5)
    axis(3, at=get_glob_chr_mid(hg, chr.vec=chr.vec), names(get_glob_chr_mid(hg, chr.vec=chr.vec)), tick=F, cex.axis=5, padj=3.3, col.axis="grey60", font=2)
    points(cr$glob_pos, cr$cr, pch=16, cex=2, col=rgb(0.5,0.5,0.5, alpha=0.4))
    segments(x0=seg$glob.start.pos, x1=seg$glob.end.pos, y0=log2(seg$mean.cr), col="black", lwd=10, lend=1) 
    box(lwd=5)
    #   Plot BAF:
    plot(1,1,'n', xlim=xlim, ylim=c(0, 1), xaxt='n', yaxt='n', xlab='', 
                ylab="", xaxs='i', yaxs='i', main='')
    axis(2, at=0.5, labels="BAF", col.axis="grey60", tick=F, line=10, font=2, cex.axis=7.5)
    axis(2, at=c(0, 0.5, 1), labels=c(0, 0.5, 1), col.tick='grey80', col.axis='grey60', cex.axis=5, las=1, lwd.tick=5)       
    abline(v=get_glob_chrom_bound(hg, chr.vec=chr.vec), col='grey70')
    abline(h=0.5, col='grey40')
    col1 = rgb(1,0,0, alpha=0.4)
    col2 = rgb(0,0,1, alpha=0.4)
    baf.vec = rep(NA, nrow(baf)*2)
    baf.vec[(1:nrow(baf))*2-1] = baf$baf
    baf.vec[(1:nrow(baf))*2] = 1-baf$baf
    points(rep(baf$glob_pos, each=2), baf.vec, pch=16, cex=2, col=rep(c(col1, col2), nrow(baf)) )
    segments(x0=seg$glob.start.pos, x1=seg$glob.end.pos, y0=seg$mean.baf, lwd=10, col="black", lend=1)
    segments(x0=seg$glob.start.pos, x1=seg$glob.end.pos, y0=1-seg$mean.baf, lwd=10, col="black", lend=1)
    box(lwd=5)
}

