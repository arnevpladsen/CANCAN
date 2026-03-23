#' make_sunrise function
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
#' make_sunrise(param1, param2)
#' @export

make_sunrise = function(cancan.res, only.total.sunrise=F, plot_confidence=T, heatmap.color="blue.to.yellow"){	
    if(only.total.sunrise){
        select.sunrise = 4
        select.iterations = length(cancan.res)
    } else {
        select.sunrise = 2:4
        #select.iterations = 1:length(cancan.res)
        select.iterations = 1
    }
    blue.yellow.ramp 	= rgb(	seq(0, 		 242/255, length=500), 
                                seq(0,		 204/255, length=500),
                                seq(1,		  15/255, length=500))
    yellow.red.ramp 	= rgb(	seq(242/255, 217/255, length=500), 
                                seq(204/255,  73/255, length=500),
                                seq(15/255,   41/255, length=500))
    yellow.white.ramp 	= rgb(	seq(242/255, 	   1, length=500), 
                                seq(204/255, 	   1, length=500),
                                seq(15/255, 	   1, length=500))
    yellow.green.ramp	= rgb(	seq( 233/255, 43/255, length=500), 
                                seq(229/255, 165/255, length=500), 
                                seq( 39/255, 132/255, length=500))
    green.blue.ramp 	= rgb(	seq( 43/255,  67/255, length=500), 
                                seq(165/255,  61/255, length=500), 
                                seq(132/255, 130/255, length=500))																			 	  
    if(heatmap.color == "white.to.blue"){
        color.ramp = c(blue.yellow.ramp, yellow.white.ramp)
    } else if(heatmap.color == "blue.to.yellow"){
        color.ramp = c(yellow.green.ramp, green.blue.ramp)
    } else {
        color.ramp = c(blue.yellow.ramp, yellow.red.ramp)
    }
    for(i in select.iterations){
        for(j in select.sunrise){
            error.mat = cancan.res[["error.list"]][[j]]
            error.mat = log(error.mat)
            min.dist = min(error.mat, na.rm=T)
            max.dist = quantile(error.mat, 0.5, na.rm=T)
            rho.vec = as.numeric(rownames(error.mat))
            psi.vec = as.numeric(colnames(error.mat))
            if(j %in% 1:3){
                if(i == 1){
                    subclonal.fraction = 0
                } else {
                    seg.error = cancan.res[[i-1]][["seg.error"]]
                    tmp.pval = seg.error[ ,match(c("pval.mu", "pval.mu0", "pval.mu1")[j], colnames(seg.error))  ]
                    subclonal = which(tmp.pval < (0.05/length(which(!is.na(tmp.pval)))))
                    seg.length = seg.error$end.pos - seg.error$start.pos + 1
                    subclonal.fraction = round(sum(seg.length[subclonal])/sum(seg.length), 2)
                }
            }
            par(mar=c(20,30,10,5))
            plot(1,1,type='n', xlim=c(min(psi.vec), max(psi.vec)), ylim=c(min(rho.vec), max(rho.vec)), 
                xaxt='n', yaxt='n', xaxs='i', yaxs='i', xlab='', ylab='', 
                main='', cex.main=2, cex.lab=1, font.lab=2)
            dx = (psi.vec[2]-psi.vec[1])/2
            dy = (rho.vec[2]-rho.vec[1])/2
            for(k in 1:nrow(error.mat)){
                for(m in 1:ncol(error.mat)){
                    sel.col = round((error.mat[k,m]-min.dist)/(max.dist-min.dist), 2) * 1000
                    sel.col = pmin(pmax(c(sel.col),1), 1000)
                    x = psi.vec[m]
                    y = rho.vec[k]
                    rect(x-dx, y-dy, x+dx, y+dy, col=color.ramp[sel.col], border=color.ramp[sel.col])
                }
            }
            rect(psi.vec[1]-dx, rho.vec[1]-dy, psi.vec[length(psi.vec)]+dx, rho.vec[length(rho.vec)]+dy, 
                lwd=3)
            title(main=c("Total CN", "Minor CN", "Major CN", "Likelihood")[j], line=2.5, cex.main=7.5, col.main="grey60")
            title(xlab='Ploidy', line=9, cex.lab=5, font.lab=2, col.lab="grey60")
            title(ylab='Tumor purity', line=10, cex.lab=5, font.lab=2, col.lab="grey60")
            x.axis = seq(round(min(psi.vec),1),max(psi.vec), 0.5)		
            axis(side=1, at=x.axis, labels=x.axis, cex.axis=5, line=3, col=NA, col.axis="grey60", lwd.tick=5)
            y.axis = seq(0,max(rho.vec), 0.2)
            axis(side=1, at=x.axis, labels=NA, cex.axis=5, col=NA, col.tick="grey60", lwd.tick=5)
            y.axis = seq(0,max(rho.vec), 0.2)
            axis(side=2, at=y.axis, labels=NA, lwd.tick=5, col=NA, col.tick="grey60")
            axis(side=2, at=y.axis, labels=y.axis, cex.axis=5, las=1, col=NA, col.axis="grey60", line=1)
            if(is.na(unlist(cancan.res[["bootstrap"]][[j]])[1])){next}
            rho.vec = unlist(lapply(cancan.res[["bootstrap"]][[j]], function(x) x[["purity"]]))
            psi.vec = unlist(lapply(cancan.res[["bootstrap"]][[j]], function(x) x[["ploidy"]]))
            col.vec = c("#F2293A", "#0468BF", "#F29F05", "pink", "purple", "green", "yellow", "blue", "black", "grey30", "grey40", "grey50", "grey60")[1:length(rho.vec)]
            if(j==4){
                segments(x0=c(0,cancan.res[["ploidy"]]), x1=c(cancan.res[["ploidy"]],cancan.res[["ploidy"]]), y0=c(cancan.res[["purity"]], 0), y1=c(cancan.res[["purity"]],cancan.res[["purity"]]), col="white", lwd=5)
            }
            box(lwd=5)
            points(rev(psi.vec), rev(rho.vec), cex=12.5, col=rev(col.vec), pch=16)
            if(plot_confidence){
                #par(mar=c(4,1,2,1.5))
                par(mar=c(20,15,10,5))
                if(is.null(cancan.res[["bootstrap"]][[j]])){
                    plot(1,1,type='n', xaxt='n', yaxt='n', xaxs='i', yaxs='i', xlab='', ylab='', main='')
                } else {
                    bs.res = lapply(cancan.res[["bootstrap"]][[j]], function(x) x[["bootstrap"]])
                    x.range = quantile(unlist(bs.res), c(0,1))
                    bs.tab = matrix(unlist(bs.res), ncol=length(bs.res))
                    error.points = -unlist(lapply(cancan.res[["bootstrap"]][[j]], function(x) log10(x$error)))
                    ylim = c(min(-bs.tab, error.points), max(-bs.tab, error.points))
                    boxplot(-bs.tab, col=col.vec, xaxt="n", yaxt="n", pch=16, ylab="", bg="grey", ylim=ylim)		
                    points(x=1:ncol(bs.tab), y=error.points, col="green", pch=16, cex=6)
                    title(main="Bootstrap", line=2.5, cex.main=6, col.main="grey60")	
                    title(ylab='Likelihood (-log10)', line=8, cex.lab=5, font.lab=2, col.lab="grey60")
                    axis(side=2, labels=NA, col=NA, lwd.ticks=5, col.ticks="grey60") 
                    axis(side=2, col=NA, cex.axis=3, col.axis="grey60", line=0.5, las=1)  
                    box(lwd=5)
                }
                
            }  
        }	
        plot_info_track(cancan.res)
    } 
}

