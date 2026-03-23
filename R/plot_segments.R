#' plot_segments function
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
#' plot_segments(param1, param2)
#' @export

plot_segments = function(cr, baf, seg, hg, case.id, file.name, chr.vec=1:22){
        png(file.name, width=7500, height=4300)
        hg = hg[hg$chr %in% chr.vec, ]
        chr.bound = get_glob_chrom_bound(hg, chr.vec=chr.vec)
        seg = convert_glob_seg(seg, hg)
        baf = convert_glob_pos(baf, hg)
        cr = convert_glob_pos(cr, hg)
        par(mfrow=c(2,1), mar=c(1,20,10,2))
        # 	Plot copy ratio:
        xlim = c(0, get_glob_max_x(hg, chr.vec=chr.vec))
        ylim = c(-2, max(cr$cr, na.rm=T))
        y.axis = seq(-1, ceiling(ylim[2]))
        plot(1,1,'n', xlim=xlim, ylim=ylim, xaxt='n', yaxt="n", xlab='', 
                    ylab="", xaxs='i', yaxs='i', main="")
        title(main=case.id, cex.main=8)
        axis(2, at=mean(ylim), labels="Copy ration log2", col.axis="grey60", tick=F, line=10, font=2, cex.axis=7.5)            
        axis(2, at=y.axis, labels=y.axis, cex.axis=4, las=1, tick=T, lwd.ticks=4)
        abline(v=get_glob_chrom_bound(hg, chr.vec=chr.vec), col='grey70')
        axis(3, at=get_glob_chr_mid(hg, chr.vec=chr.vec), names(get_glob_chr_mid(hg, chr.vec=chr.vec)), tick=F, cex.axis=5, padj=2)
        points(cr$glob_pos, cr$cr, pch=16, cex=4, col=rgb(0,0,0, alpha=0.2))
        segments(x0=seg$glob.start.pos, x1=seg$glob.end.pos, y0=log2(seg$mean.cr), col="red", lwd=15, lend=1) 
        # 	Plot raw BAF:
        par(mar=c(4,20,4,2))
        xlim = c(0, get_glob_max_x(hg, chr.vec=chr.vec))
        ylim = c(0, 1)
        plot(1,1,'n', xlim=xlim, ylim=ylim, xaxt='n', yaxt="n", xlab='', ylab="", xaxs='i', yaxs='i', main='')
        axis(2, at=mean(ylim), labels="BAF", col.axis="grey60", tick=F, line=10, font=2, cex.axis=7.5)            
        axis(2, at=c(0, 0.5, 1), labels=c(0, 0.5, 1), cex.axis=4, las=1, tick=T, lwd.ticks=4) 
        abline(v=get_glob_chrom_bound(hg, chr.vec=chr.vec), col='grey70')
        axis(3, at=get_glob_chr_mid(hg, chr.vec=chr.vec), names(get_glob_chr_mid(hg, chr.vec=chr.vec)), tick=F, cex.axis=5, padj=2)
        abline(h=0.5, col='grey40')
        col1 = rgb(1,0,0, alpha=0.4)
        col2 = rgb(0,0,1, alpha=0.4)
        baf.vec = rep(NA, nrow(baf)*2)
        baf.vec[(1:nrow(baf))*2-1] = baf$baf
        baf.vec[(1:nrow(baf))*2] = 1-baf$baf
        points(rep(baf$glob_pos, each=2), baf.vec, pch=16, cex=4, col=rep(c(col1, col2), nrow(baf)) )
        segments(x0=seg$glob.start.pos, x1=seg$glob.end.pos, y0=seg$mean.baf, lwd=30, col="springgreen2", lend=1)
        segments(x0=seg$glob.start.pos, x1=seg$glob.end.pos, y0=1-seg$mean.baf, lwd=30, col="springgreen2", lend=1)
        dev.off()
    }

