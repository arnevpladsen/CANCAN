#' plot_copy function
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
#' plot_copy(param1, param2)
#' @export

plot_copy = function(cr, raw.baf, norm.baf, hg, case.id, file.name, chr.vec=1:22, phase.baf=F){
    #pdf(file.name, width=14, height=8)
    png(file.name, width=7500, height=4300)
    chr.bound = get_glob_chrom_bound(hg, chr.vec=chr.vec)
    par(mfrow=c(3,1), mar=c(1,20,10,2))
    # 	Plot copy ratio:
    xlim = c(0, get_glob_max_x(hg, chr.vec=chr.vec))
    ylim = c(-2, max(cr$cr, na.rm=T))
    y.axis = seq(-1, ceiling(ylim[2]))
    plot(1,1,'n', xlim=xlim, ylim=ylim, xaxt='n', yaxt='n', xlab='', 
                ylab='', xaxs='i', yaxs='i', main="")
    title(main=case.id, cex.main=10)
    axis(2, at=mean(ylim), labels="Copy ration log2", col.axis="grey60", tick=F, line=10, font=2, cex.axis=7.5)            
    axis(2, at=y.axis, labels=y.axis, cex.axis=4, las=1, tick=T, lwd.ticks=4)
    abline(v=get_glob_chrom_bound(hg, chr.vec=chr.vec), col='grey70')
    axis(3, at=get_glob_chr_mid(hg, chr.vec=chr.vec), names(get_glob_chr_mid(hg, chr.vec=chr.vec)), tick=F, cex.axis=5, padj=2)
    points(cr$glob_pos, cr$cr, pch=16, cex=4, col=rgb(0,0,0, alpha=0.2))
    # 	Plot raw BAF:
    par(mar=c(1,20,4,2))
    xlim = c(0, get_glob_max_x(hg, chr.vec=chr.vec))
    ylim = c(0, 1)
    plot(1,1,'n', xlim=xlim, ylim=ylim, xaxt='n', yaxt='n', xlab='', 
                ylab="", xaxs='i', yaxs='i', main='')
    axis(2, at=mean(ylim), labels="Raw BAF", col.axis="grey60", tick=F, line=10, font=2, cex.axis=7.5)            
    axis(2, at=c(0, 0.5, 1), labels=c(0, 0.5, 1), cex.axis=4, las=1, tick=T, lwd.ticks=4)
    abline(v=get_glob_chrom_bound(hg, chr.vec=chr.vec), col='grey70')
    axis(3, at=get_glob_chr_mid(hg, chr.vec=chr.vec), names(get_glob_chr_mid(hg, chr.vec=chr.vec)), tick=F, cex.axis=5, padj=2)
    abline(h=0.5, col='grey40')
    col1 = rgb(1,0,0, alpha=0.6)
    col2 = rgb(0,0,1, alpha=0.6)
    baf.vec = rep(NA, nrow(raw.baf)*2)
    baf.vec[(1:nrow(raw.baf))*2-1] = raw.baf$baf
    baf.vec[(1:nrow(raw.baf))*2] = 1-raw.baf$baf
    points(rep(raw.baf$glob_pos, each=2), baf.vec, pch=16, cex=4, col=rep(c(col1, col2), nrow(raw.baf)) )
    # 	Plot normalized BAF:
    par(mar=c(4,20,4,2))
    xlim = c(0, get_glob_max_x(hg, chr.vec=chr.vec))
    ylim = c(0, 1)
    plot(1,1,'n', xlim=xlim, ylim=ylim, xaxt='n', xlab='', 
                ylab="", xaxs='i', yaxs='i', main='')
    axis(2, at=mean(ylim), labels=ifelse(phase.baf, "Phased BAF", "Normalized BAF"), col.axis="grey60", tick=F, line=10, font=2, cex.axis=7.5)            
    axis(2, at=c(0, 0.5, 1), labels=c(0, 0.5, 1), cex.axis=4, las=1, tick=T, lwd.ticks=4)
    abline(v=get_glob_chrom_bound(hg, chr.vec=chr.vec), col='grey70')
    axis(3, at=get_glob_chr_mid(hg, chr.vec=chr.vec), names(get_glob_chr_mid(hg, chr.vec=chr.vec)), tick=F, cex.axis=5, padj=2)
    abline(h=0.5, col='grey40')
    col1 = rgb(1,0,0, alpha=0.6)
    col2 = rgb(0,0,1, alpha=0.6)
    baf.vec = rep(NA, nrow(norm.baf)*2)
    baf.vec[(1:nrow(norm.baf))*2-1] = norm.baf$baf
    baf.vec[(1:nrow(norm.baf))*2] = 1-norm.baf$baf
    points(rep(norm.baf$glob_pos, each=2), baf.vec, pch=16, cex=4, col=rep(c(col1, col2), nrow(norm.baf)) )
    dev.off()
}

