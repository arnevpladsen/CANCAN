#' plot_chr_seg_gene function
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
#' plot_chr_seg_gene(param1, param2)
#' @export

plot_chr_seg_gene = function(gene.vec, cancan.res, seg, hg, gene.ref, plot.path, case.id="", min.frag.length=0, plot.n.total=10, focal.interval=5*10^5){
    cr = seg[["cr"]]
	baf = seg[["baf"]]
    s = cancan.res[[length(cancan.res)]][["as.cn"]]
    s.error = cancan.res[[length(cancan.res)]][["seg.error"]]
	gene.tab = gene.ref[gene.ref$gene.name %in% gene.vec, ]
    pdf(plot.path, width=8, height=5)
    for(h in 1:nrow(gene.tab)){	
		sel.seg.gene = which(s$chr==gene.tab$chr[h] & s$end.pos>=(gene.tab$start.pos[h]) & 
			s$start.pos<=(gene.tab$end.pos[h]))
        for(g in 1:length(sel.seg.gene)){
            sel.seg = which(s$chr==gene.tab$chr[h] & s$end.pos>=(gene.tab$start.pos[h]-focal.interval) & 
                s$start.pos<=(gene.tab$end.pos[h]+focal.interval))
            n.max.tot = max(pmin(s$total.cn[sel.seg], plot.n.total), na.rm=T)
            n.max.tot = pmax(n.max.tot, 4)
            arm.bound = hg$end.pos[hg$chr==gene.tab$chr[h] & hg$arm=='p']
            #main = paste(mut$Hugo_Symbol[h], "-", mut$Variant_Type[h])
            #main = gene.vec[h]
            scale.f = 1.4
            layout(mat=matrix(c(1,2,3,4,4,4,1,2,3,4,4,4,1,7,7,8,5,6), ncol=3, byrow=F), heights=c(0.4,0.6,0.6,1,1,1), widths=c(1,1,1))

            ## 	Plot Title
            par(mar=c(0,4,0,0.5))
            plot(1,1,'n', xlim=c(0,2), ylim=c(0,2), xaxt='n', yaxt='n', xlab='', 
                ylab='', xaxs='i', yaxs='i', main="", bty="n")
            text(1,1, labels=case.id, font=2, cex=2)
            
            ##	Plot LogR
            xlim = c(gene.tab$start.pos[h]-focal.interval, gene.tab$start.pos[h]+focal.interval)			
            cr.sub = cr[which(cr$chr == gene.tab$chr[h] & cr$pos >= xlim[1], cr$pos <= xlim[2]), ]
            logr = log2(cr.sub$cr-min(cr.sub$cr)+1)
            par(mar=c(0.2,4,0.5,0.5))
            plot(cr.sub$pos,logr, xlim=xlim, ylim=quantile(logr, c(0.01,0.995)), xaxt='n', yaxt='n', xlab='', 
                ylab="Copy ratio", xaxs='i', yaxs='i', main="",  pch=16, cex=0.5, col="grey30", mgp=c(2,0,0))
            seg.sub = seg[["comb.seg"]]
            seg.sub = seg.sub[seg.sub$chr==gene.tab$chr[h], ]
            segments(x0=seg.sub$start.pos, x1=seg.sub$end.pos, y0=log2(log2(seg.sub$mean.cr)-min(cr.sub$cr)+1), lwd=2)
            segments(x0=s.error$start.pos[sel.seg.gene[g]], x1=s.error$end.pos[sel.seg.gene[g]], y0=log2(log2(s.error$mean.cr[sel.seg.gene[g]])-min(cr.sub$cr)+1), lwd=2, col="red")

            ## Plot BAF
            baf.sub = baf[which(baf$chr == gene.tab$chr[h] & baf$pos >= xlim[1], baf$pos <= xlim[2]), ]
            par(mar=c(0.5,4,0.2,0.5))
            plot(-1, -1, xlim=xlim, ylim=c(0,1), xaxt='n', yaxt='n', xlab='', 
                ylab="BAF", xaxs='i', yaxs='i', main="", mgp=c(2,0,0))
            abline(h=0.5, col="grey70")
            points(baf.sub$pos,baf.sub$baf, pch=16, cex=0.5, col="grey30")
            axis(side=2, at=c(0,0.5,1), c(0,0.5,1), col=NA, col.tick='grey80', col.axis='grey60', 
                cex.axis=1, mgp=c(2,0.5,0))
            segments(x0=seg.sub$start.pos, x1=seg.sub$end.pos, y0=seg.sub$mean.baf, lwd=0.5, col="blue")
            segments(x0=seg.sub$start.pos, x1=seg.sub$end.pos, y0=1-seg.sub$mean.baf, lwd=0.5, col="blue")

            ## Plot chromosomes
            par(mar=c(2,4,0.5,0.5))
            plot(1,1,'n', xlim=xlim, ylim=c(-0.3,n.max.tot*scale.f), xaxt='n', yaxt='n', xlab='', 
                ylab='', xaxs='i', yaxs='i', main="", bty="n")
                segments(arm.bound, 0, y1=n.max.tot, col='grey80', lwd=2)
                axis(side=2, at=(1:n.max.tot)-0.5, labels=1:n.max.tot, col=NA, col.tick='grey80', 
                    col.axis='grey60', cex.axis=1, mgp=c(2,0.5,0))	
            for(i in sel.seg){
                for(j in 1:s$total.cn[i]){
                    if(is.na(s$minor.cn[i]) & is.na(s$major.cn[i])){
                        col.select = "grey60"
                    } else {
                        col.select = ifelse(j>s$minor.cn[i], "#0F5959", "#238C79") 
                    }
                    plot_chr_mut(s$start.pos[i], s$end.pos[i], y.coor=j, color=col.select, focal.interval)				
                }
            }
            legend('topright', legend=c("Major","Minor"), fill=c("#0F5959", "#238C79"), bg="white", bty="n")	
            legend('topleft', legend=paste0("Chr: ", gene.tab$chr[h], "\n", gene.vec[h]), bty="n", text.font=2, xjust=0)
            abline(v=c(gene.tab$start.pos[h], gene.tab$end.pos[h]), lwd=3, col="red", lty=2)		
            bins = round((diff(xlim)/8)/10^(floor(log10(diff(xlim)/8)))) * 10^floor(log10(diff(xlim)/8))
            bin.seq = seq(0, xlim[2]+bins, bins)
            bin.seq = bin.seq[bin.seq>xlim[1]-bins]
            col.vec = rep(c("black", "white"), length(bin.seq))
            for(i in 1:(length(bin.seq)-1)){
                rect(bin.seq[i], -0.3, bin.seq[i+1], -0.2, col=col.vec[i])
            }
            rect(xlim[1], -0.3, xlim[2], n.max.tot*scale.f)	
            axis(side=1, at=bin.seq, labels=paste(bin.seq/10^6, "MB"), col.axis="grey60", 
                cex.axis=0.6, tick=F, line=-1)
                        
            ## Plot number of mutations
            
            plot(1,1,'n', xlim=c(0,3), ylim=c(0,4), xaxt='n', yaxt='n', xlab='', 
                ylab='', xaxs='i', yaxs='i', main="", bty="n")
            
            ## Plot VAF
            
            plot(1,1,'n', xlim=c(3,6), ylim=c(0,4), xaxt='n', yaxt='n', xlab='', 
                ylab='', xaxs='i', yaxs='i', main="", bty="n")
            
            ## Plot metadata
            seg.info = cancan.res[[length(cancan.res)]][["seg.error"]][sel.seg.gene[g], ]
            bonf.thresh = 0.05 / nrow(cancan.res[[length(cancan.res)]][["seg.error"]])
            cr.select =     cr.sub$end >= gene.tab$start.pos[h] & 
                            cr.sub$end >= s.error$start.pos[sel.seg.gene[g]] &
                            cr.sub$start <= gene.tab$end.pos[h] &
                            cr.sub$start <= s.error$end.pos[sel.seg.gene[g]]
            gene.cr = 2^cr.sub$cr[cr.select]
            se.gene.cr = round(sd(gene.cr, na.rm=T)/(sqrt(length(gene.cr))), 8)
            critical.value = qt(0.975, length(gene.cr)-1) # 95 percent conf interval
            gene.mean.cr = mean(gene.cr, na.rm=T)
            rho = cancan.res[[length(cancan.res)]][["rho"]]
            psi = cancan.res[[length(cancan.res)]][["psi"]]
            alpha = calculate_alpha(s.error, rho, psi)
            gene.cn = round((gene.mean.cr - 2*alpha*(1-rho)) / (rho*alpha),2)
            gene.cn.upper = round(((gene.mean.cr + (critical.value*se.gene.cr)) - 2*alpha*(1-rho)) / (rho*alpha),2)
            gene.cn.lower = round(((gene.mean.cr - (critical.value*se.gene.cr)) - 2*alpha*(1-rho)) / (rho*alpha),2)
            par(mar=c(0.5,0,0.5,0.5))
            plot(1,1,'n', xlim=c(0,6), ylim=c(-12.5,0), xaxt='n', yaxt='n', xlab='', 
                ylab='', xaxs='i', yaxs='i', main="", bty="n")
            rect(0,-12.5,6,0)
                text(0.2, -1, paste0("CN total: ", round(seg.info$mu, 2), " (",  ifelse(seg.info$pval.mu<bonf.thresh, "subclonal", "clonal"), ")"), font=2, adj=0)
                text(0.2, -2, paste0("P-value CN total: ", round(seg.info$pval.mu, 5)), font=2, adj=0)
                text(0.2, -3.4, paste0("CN major: ", round(seg.info$mu1, 2), " (", ifelse(seg.info$pval.mu1<bonf.thresh, "subclonal", "clonal"), ")"), font=2, adj=0)
                text(0.2, -4.4, paste0("P-value CN major: ", round(seg.info$pval.mu1, 5)), font=2, adj=0)
                text(0.2, -5.8, paste0("CN minor: ", round(seg.info$mu0, 2), " (", ifelse(seg.info$pval.mu0<bonf.thresh, "subclonal", "clonal"), ")"), font=2, adj=0)
                text(0.2, -6.8, paste0("P-value CN minor: ", round(seg.info$pval.mu0, 5)), font=2, adj=0)
                text(0.2, -8.2, paste0("Ploidy: ", round(cancan.res[[length(cancan.res)]][["psi"]], 2)), font=2, adj=0)
                text(0.2, -9.2, paste0("Purity: ", round(cancan.res[[length(cancan.res)]][["rho"]], 2)), font=2, adj=0)
                text(0.2, -10.6, paste0("Gene-specific total CN: ", gene.cn), font=2, adj=0)
                text(0.2, -11.6, paste0("Gene-specific total CN 95% conf: ", gene.cn.lower, "-", gene.cn.upper), font=2, adj=0)
        }
    }       
    dev.off()	
}

