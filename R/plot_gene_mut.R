#' plot_gene_mut function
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
#' plot_gene_mut(param1, param2)
#' @export

plot_gene_mut = function(cancan.res, gene.vec=NULL, seg, hg, gene.ref, plot.path, case.id="", min.frag.length=0, plot.n.total=10, focal.interval=5*10^5, thresh.pval=0.01){
    cr = seg[["cr"]]
    baf = seg[["baf"]]
    s = cancan.res[["as.cn"]]
    s.error = cancan.res[["seg.error"]]
    if("mutation.cn" %in% names(cancan.res)){
        mut = cancan.res[["mutation.cn"]]
        gene.tab.tmp1 = data.frame(chr=mut$chr, start.pos=mut$start, end.pos=mut$start, gene.id=rep("", nrow(mut)), gene.name=mut$gene, type=rep("mutation", nrow(mut)))
    } else {
        gene.tab.tmp1 = as.data.frame(matrix("", nrow=0, ncol=6, dimnames=list(NULL, c("chr", "start.pos", "end.pos", "gene.id", "gene.name", "type"))))
    }
    if(!is.null(gene.vec)){
        gene.tab.tmp2 = cbind(gene.ref[match(gene.vec, gene.ref$gene.name), ], type=rep("gene", length(gene.vec)))
    } else {
        gene.tab.tmp2 = as.data.frame(matrix("", nrow=0, ncol=6, dimnames=list(NULL, c("chr", "start.pos", "end.pos", "gene.id", "gene.name", "type"))))
    }
    gene.tab = rbind(gene.tab.tmp1, gene.tab.tmp2)
    pdf(plot.path, width=8, height=8)
    for(h in 1:nrow(gene.tab)){	
        sel.seg.gene = which(s$chr==gene.tab$chr[h] & s$end.pos>=(gene.tab$start.pos[h]) & 
            s$start.pos<=(gene.tab$end.pos[h]))
        for(g in 1:length(sel.seg.gene)){
            sel.seg = which(s$chr==gene.tab$chr[h] & s$end.pos>=(gene.tab$start.pos[h]-focal.interval) & 
                s$start.pos<=(gene.tab$end.pos[h]+focal.interval))
            if(length(sel.seg)==0){
                print(paste("No copy number data for", gene.tab$gene.name[h], gene.tab$type[h]))
                next
            }
            n.max.tot = max(pmin(s$total.cn[sel.seg], plot.n.total), na.rm=T)
            n.max.tot = pmax(n.max.tot, 4)
            arm.bound = hg$end.pos[hg$chr==gene.tab$chr[h] & hg$arm=='p']
            scale.f = 1.4
            layout(mat=matrix(c(1,1,2,2,3,3,4,4,5,6,5,7), ncol=2, byrow=T), heights=c(0.4,0.6,0.6,1,0.5,0.5), widths=c(1,1,1))

            ## 	Plot Title
            par(mar=c(0,4,0,4))
            plot(1,1,'n', xlim=c(0,2), ylim=c(0,2), xaxt='n', yaxt='n', xlab='', 
                ylab='', xaxs='i', yaxs='i', main="", bty="n")
            text(1,1, labels=case.id, font=2, cex=2)
            
            ##	Plot LogR
            xlim = c(gene.tab$start.pos[h]-focal.interval, gene.tab$start.pos[h]+focal.interval)			
            cr.sub = cr[which(cr$chr == gene.tab$chr[h] & cr$pos >= xlim[1], cr$pos <= xlim[2]), ]
            #logr = log2(cr.sub$cr-min(cr.sub$cr)+10)
            logr = cr.sub$cr-min(cr.sub$cr)
            par(mar=c(0.2,4,0.5,2))
            plot(cr.sub$pos,logr, xlim=xlim, ylim=quantile(logr, c(0.01,0.995)), xaxt='n', yaxt='n', xlab='', 
                ylab="Copy ratio", xaxs='i', yaxs='i', main="",  pch=16, cex=0.5, col="grey30", mgp=c(2,0,0))
            seg.sub = seg[["comb.seg"]]
            seg.sub = seg.sub[seg.sub$chr==gene.tab$chr[h], ]
            abline(v=c(gene.tab$start.pos[h], gene.tab$end.pos[h]), lwd=1, col="grey80", lty=2)		
            #segments(x0=seg.sub$start.pos, x1=seg.sub$end.pos, y0=log2(log2(seg.sub$mean.cr)-min(cr.sub$cr)+10), lwd=2)
            segments(x0=seg.sub$start.pos, x1=seg.sub$end.pos, y0=log2(seg.sub$mean.cr)-min(cr.sub$cr), lwd=2)
            #segments(x0=s.error$start.pos[sel.seg.gene[g]], x1=s.error$end.pos[sel.seg.gene[g]], y0=log2(log2(s.error$mean.cr[sel.seg.gene[g]])-min(cr.sub$cr)+10), lwd=2, col="red")
            segments(x0=s.error$start.pos[sel.seg.gene[g]], x1=s.error$end.pos[sel.seg.gene[g]], y0=log2(s.error$mean.cr[sel.seg.gene[g]])-min(cr.sub$cr), lwd=2, col="red")

            ## Plot BAF
            baf.sub = baf[which(baf$chr == gene.tab$chr[h] & baf$pos >= xlim[1], baf$pos <= xlim[2]), ]
            par(mar=c(0.5,4,0.2,2))
            plot(-1, -1, xlim=xlim, ylim=c(0,1), xaxt='n', yaxt='n', xlab='', 
                ylab="BAF", xaxs='i', yaxs='i', main="", mgp=c(2,0,0))
            abline(h=0.5, col="grey70")
            abline(v=c(gene.tab$start.pos[h], gene.tab$end.pos[h]), lwd=1, col="grey80", lty=2)		
            points(baf.sub$pos,baf.sub$baf, pch=16, cex=0.5, col="grey30")
            axis(side=2, at=c(0,0.5,1), c(0,0.5,1), col=NA, col.tick='grey80', col.axis='grey60', 
                cex.axis=1, mgp=c(2,0.5,0))
            segments(x0=seg.sub$start.pos, x1=seg.sub$end.pos, y0=seg.sub$mean.baf, lwd=0.5, col="blue")
            segments(x0=seg.sub$start.pos, x1=seg.sub$end.pos, y0=1-seg.sub$mean.baf, lwd=0.5, col="blue")

            ## Plot chromosomes
            par(mar=c(2,4,0.5,2))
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
            legend('topleft', legend=paste0("Chr: ", gene.tab$chr[h], "\n", gene.tab$gene.name[h]), bty="n", text.font=2, xjust=0)
            abline(v=c(gene.tab$start.pos[h], gene.tab$end.pos[h]), lwd=1, col="grey80", lty=2)		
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
            
            ## Plot metadata
            rho = cancan.res[["purity"]]
            psi = cancan.res[["ploidy"]]
            seg.info = s.error[sel.seg.gene[g], ]
            pval.tab = s.error[, c("pval.mu0", "pval.mu1", "pval.mu")]
            bonf.thresh = thresh.pval / length(which(!is.na(pval.tab)))
            if(gene.tab$type[h] == "gene"){
                cr.select =     cr.sub$end >= gene.tab$start.pos[h] & 
                                cr.sub$end >= s.error$start.pos[sel.seg.gene[g]] &
                                cr.sub$start <= gene.tab$end.pos[h] &
                                cr.sub$start <= s.error$end.pos[sel.seg.gene[g]]
                gene.cr = 2^cr.sub$cr[cr.select]
                se.gene.cr = round(sd(gene.cr, na.rm=T)/(sqrt(length(gene.cr))), 8)
                critical.value = qt(0.975, length(gene.cr)-1) # 95 percent conf interval
                gene.mean.cr = mean(gene.cr, na.rm=T)

                alpha = calculate_alpha(s.error, rho, psi)
                gene.cn = round((gene.mean.cr - 2*alpha*(1-rho)) / (rho*alpha),2)
                gene.cn.upper = round(((gene.mean.cr + (critical.value*se.gene.cr)) - 2*alpha*(1-rho)) / (rho*alpha),2)
                gene.cn.lower = round(((gene.mean.cr - (critical.value*se.gene.cr)) - 2*alpha*(1-rho)) / (rho*alpha),2)
            }
            par(mar=c(2,4,0.5,0.5))
            plot(1,1,'n', xlim=c(0,6), ylim=c(-12.5,2), xaxt='n', yaxt='n', xlab='', 
                ylab='', xaxs='i', yaxs='i', main="", bty="n")
            rect(0,-8,6,2, col="grey95", border="white")
            rect(0,0.55,6,2, col="grey85", border="white")
            abline(h=0:-7+0.55, col="white", lwd=0.5)
            text(0.2, 1.2, paste0(ifelse(gene.tab$type[h]=="gene", gene.tab$gene.name[h], mut$plot_id[h]), " (", gene.tab$type[h], ")"), font=2, adj=0, cex=1.1)
            text(rep(0.2, 8), 0:-7, c("Purity", "Ploidy", "Gene-spes. CN", "CR bins in seg.", "SNPs in seg.", "Clonality seg.", "Tumor % mutated", "Mutation type"), font=2, adj=0)
            text(rep(2.5, 8), 0:-7, c(
                round(cancan.res[["purity"]], 2),
                round(cancan.res[["ploidy"]], 2),
                ifelse(gene.tab$type[h]=="gene", paste0(gene.cn, " (", gene.cn.lower, "-", gene.cn.upper, ")"), "-"),
                s.error$n.cr[sel.seg.gene[g]],
                s.error$n.baf[sel.seg.gene[g]],
                ifelse(s$cn.clonal[sel.seg.gene[g]]==1, "clonal", "subclonal"),
                ifelse("mutation.cn" %in% names(cancan.res), paste(round(mut$alpha[h]*100), "%"), "-"),
                ifelse("mutation.cn" %in% names(cancan.res), ifelse(mut$germline[h], "germline", "somatic"), "-")
                ), font=1, adj=0)
            
            rect(0,-12.5,6,-9.45, col="grey95", border="white")
            rect(0,-9.45,6,-8.45, col="grey85", border="white")
            abline(h=-(12:8)+0.55, col="white", lwd=0.5)
            text(c(1.6,2.8,4,5.2), rep(-9,4), c("CN abs.", "CN cont.", "Clonal status", "P-value"), font=2, adj=0.5)
            text(rep(0.2, 3), c(-10, -11, -12), c("Total", "Major", "Minor"), font=2, adj=0)
            text(c(1.6,2.8,4,5.2), rep(-10,4), c(s$total.cn[sel.seg.gene[g]], round(seg.info$mu, 2), ifelse(seg.info$pval.mu<bonf.thresh, "subclonal", "clonal"), custom_format_pval(seg.info$pval.mu)), font=1, adj=0.5)
            text(c(1.6,2.8,4,5.2), rep(-11,4), c(s$major.cn[sel.seg.gene[g]], round(seg.info$mu1, 2), ifelse(is.na(seg.info$pval.mu1), "-",   ifelse(seg.info$pval.mu1<bonf.thresh, "subclonal", "clonal")), ifelse(is.na(seg.info$pval.mu1), "-", custom_format_pval(seg.info$pval.mu1))), font=1, adj=0.5)
            text(c(1.6,2.8,4,5.2), rep(-12,4), c(s$minor.cn[sel.seg.gene[g]], round(seg.info$mu0, 2), ifelse(is.na(seg.info$pval.mu0), "-",   ifelse(seg.info$pval.mu0<bonf.thresh, "subclonal", "clonal")), ifelse(is.na(seg.info$pval.mu0), "-", custom_format_pval(seg.info$pval.mu0))), font=1, adj=0.5)

            ## Plot number of mutations
            if(gene.tab$type[h]=="mutation"){
                tot.cn = mut$total.cn[h] 
                if(tot.cn>=1){
                nr = 4	# n per row
                nrows = ceiling(tot.cn/nr)
                par(mar=c(0.5,0,0.5,2))
                plot(1,1,'n', xlim=c(0,3), ylim=c(0,4), xaxt='n', yaxt='n', xlab='', 
                    ylab='', xaxs='i', yaxs='i', main="", bty="n")
                rect(0,0,3,4)
                bin.y = 3/nrows	
                start.y.vec = rep(1:nrows*bin.y-(bin.y/2)+0.5, each=4)
                    for(i in 1:tot.cn){
                        start.x = (i-(floor((i-0.01)/nr)*nr))/nr*1.7 + 0.7 
                        start.y = start.y.vec[i] 
                        mut.col = ifelse(i>mut$kappa[h], "#238C79", "#FE0D00")
                        points(start.x, start.y, bg=mut.col, pch=21, cex=3)
                    }
                text(x=c(0.2, 0.2), y=c(1.4,2.6), labels=c("Variant", "Wild-type"), pos=4, font=2)
                points(x=c(0.14, 0.14), y=c(1.4,2.6), pch=22, bg=c("#FE0D00", "#238C79"), cex=2.5)
                lines(x=c(0.8,0.8), y=c(0,14), col="grey80")		
                }
                ## Plot VAF
                par(mar=c(2,0,0.5,2))
                plot(1,1,'n', xlim=c(3,6), ylim=c(0,4), xaxt='n', yaxt='n', xlab='', 
                    ylab='', xaxs='i', yaxs='i', main="", bty="n")
                rect(3,0,6,4)
                vaf = mut$vaf[h]
                #alt.c = mut$t_alt_count[h]
                tot.c = mut$n_tot[h]
                alt.c = round(vaf*tot.c)
                sl = 2.5
                x.s.start = 3.25
                y.s = 2
                lines(x=c(x.s.start, x.s.start+sl), y=c(y.s, y.s), lwd=2)
                segments(x0=x.s.start+(c(0,0.5,1)*sl), y0=y.s-0.1, y1=y.s+0.1, lwd=2, lend=2)
                points(x=x.s.start+(sl*vaf), y=y.s, pch=21, cex=2, bg="#0F5959")
                text(x=x.s.start+(c(0,0.5,1)*sl), y=y.s-0.5, labels=c(0,0.5,1))
                text(x=4.5, y=3.5, labels=paste0("VAF = ", round(vaf, 2), " (", alt.c, "/", tot.c, ") reads" ), 
                    cex=1, font=2, col="grey20")
            }
        }
    }       
    dev.off()	
}

