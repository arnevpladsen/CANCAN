#' plot_chr_seg function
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
#' plot_chr_seg(param1, param2)
#' @export

plot_chr_seg = function(cancan.res, hg, min.frag.length=0, plot.n.minor=4, plot.n.major=6, plot.n.total=10){
    as.cn = cancan.res[["as.cn"]]
    s = continuous_segments(as.cn, hg)
    cumsum.glob.pos = hg$end.pos[which(hg$arm=='q')]
    max.x.axis = sum(cumsum.glob.pos)
    cumsum.glob.pos = cumsum(c(0, cumsum.glob.pos[-length(cumsum.glob.pos)]))
    names(cumsum.glob.pos) = hg$chr[which(hg$arm=='q')]
    s$glob.start = s$start.pos + cumsum.glob.pos[match(s$chr, 
        names(cumsum.glob.pos))]
    s$glob.end = s$end.pos + cumsum.glob.pos[match(s$chr, 
        names(cumsum.glob.pos))]
    arm.bound = convert_glob_seg(hg[hg$arm=="p", ], hg)$glob.end.pos
    xlim = c(0, max.x.axis)
    n.max.tot = max(pmin(s$total.cn, plot.n.total), na.rm=T)
    mut.y = n.max.tot*0.02
    plot(1,1,'n', xlim=xlim, ylim=c(-mut.y, n.max.tot), xaxt='n', yaxt='n', xlab='', 
        ylab='', xaxs='i', yaxs='i', main='', bty="n")
    segments(arm.bound, 0, y1=n.max.tot, col='grey90', lwd=2.5)
    if(length(cumsum.glob.pos)>1){
        segments(cumsum.glob.pos[-1], 0, y1=n.max.tot, col='grey80', lwd=10)
    }
    axis(side=2, at=(1:n.max.tot)-0.5, labels=1:n.max.tot, col=NA, col.tick='grey80', 
        col.axis='grey60', cex.axis=5, las=1, lwd.tick=5)   
    axis(2, at=n.max.tot/2, labels="Copy number", col.axis="grey60", tick=F, line=10, font=2, cex.axis=7.5)
    mut.tab = cancan.res[["mutation.cn"]]
    if(!is.null(mut.tab)){
        glob.pos.mut = mut.tab$start + cumsum.glob.pos[match(mut.tab$chr, 
            names(cumsum.glob.pos))]
        segments(glob.pos.mut, 0, y1=-mut.y, col="red", lwd=7.5, lend=1)
        #mtext(side=2, at=-mut.y/2, text="Mutations", col="grey60", las=2, cex=2, line=1, font=2)
    }
    for(i in 1:nrow(s)){
        if(s$total.cn[i]==0){next}
        for(j in 1:s$total.cn[i]){
            if(is.na(s$minor.cn[i]) & is.na(s$major.cn[i])){
                col.select = "grey60"
            } else {
                col.select = ifelse(j>s$minor.cn[i], "#216E6E", "#945119")          
            }
            plot_chr(s$glob.start[i], s$glob.end[i], y.coor=j, color=col.select)    
        }
    }
    legend('topright', legend=c("NA","Major","Minor"), fill=c('grey60',"#216E6E", "#945119"), 
        border="grey60", bg="white", cex=5)
    rect(xlim[1], 0, xlim[2], n.max.tot, lwd=5)     
}

