#' plot_chr_seg_mut function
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
#' plot_chr_seg_mut(param1, param2)
#' @export

plot_chr_seg_mut = function(cancan.res, hg, cr, baf, case.id, min.frag.length=0, plot.n.total=10, focal.interval=3*10^7){
	as.cn = cancan.res[[length(cancan.res)]][["as.cn"]]
	s = continuous_segments(as.cn, hg)	
	mut = cancan.res[[length(cancan.res)]][["mutation.cn"]]
	for(h in 1:nrow(mut)){	
		sel.seg = which(s$chr==mut$chr[h] & s$end.pos>=(mut$start[h]-focal.interval) & 
			s$start.pos<=(mut$start[h]+focal.interval))
		n.max.tot = max(pmin(s$total.cn[sel.seg], plot.n.total), na.rm=T)
		n.max.tot = pmax(n.max.tot, 4)
		arm.bound = hg$end.pos[hg$chr==mut$chr[h] & hg$arm=='p']
		#main = paste(mut$Hugo_Symbol[h], "-", mut$Variant_Type[h])
		main = mut$plot_id[h]
		scale.f = 1.4
		layout(mat=matrix(c(1,2,3,4,4,4,1,2,3,4,4,4,1,8,8,7,5,6), ncol=3, byrow=F), heights=c(0.4,0.6,0.6,1,1,1), widths=c(1,1,1))

		## 	Plot Title
		par(mar=c(0,4,0,0.5))
		plot(1,1,'n', xlim=c(0,2), ylim=c(0,2), xaxt='n', yaxt='n', xlab='', 
			ylab='', xaxs='i', yaxs='i', main="", bty="n")
		text(1,1, labels=case.id, font=2, cex=2)
		
		##	Plot LogR
		xlim = c(mut$start[h]-focal.interval, mut$start[h]+focal.interval)			
		cr.sub = cr[which(cr$chr == mut$chr[h] & cr$pos >= xlim[1], cr$pos <= xlim[2]), ]
		logr = log2(cr.sub$cr-min(cr.sub$cr)+1)
		par(mar=c(0.2,4,0.5,0.5))
		plot(cr.sub$pos,logr, xlim=xlim, ylim=quantile(logr, c(0.01,0.995)), xaxt='n', yaxt='n', xlab='', 
			ylab="Copy ratio", xaxs='i', yaxs='i', main="",  pch=16, cex=0.5, col="grey30", mgp=c(2,0,0))

		## Plot BAF
		baf.sub = baf[which(baf$chr == mut$chr[h] & baf$pos >= xlim[1], baf$pos <= xlim[2]), ]
		par(mar=c(0.5,4,0.2,0.5))
		plot(-1, -1, xlim=xlim, ylim=c(0,1), xaxt='n', yaxt='n', xlab='', 
			ylab="BAF", xaxs='i', yaxs='i', main="", mgp=c(2,0,0))
		abline(h=0.5, col="grey70")
		points(baf.sub$pos,baf.sub$baf, pch=16, cex=0.5, col="grey30")
		axis(side=2, at=c(0,0.5,1), c(0,0.5,1), col=NA, col.tick='grey80', col.axis='grey60', 
			cex.axis=1, mgp=c(2,0.5,0))

		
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
		legend('topleft', legend=main, bty="n", text.font=2)
		abline(v=mut$start[h], lwd=3, col="red", lty=2)		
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
		tot.cn = mut$total.cn[h] 
		if(tot.cn>=1){
		nr = 4	# n per row
		nrows = ceiling(tot.cn/nr)
		par(mar=c(0.5,0,0.5,0.5))
		plot(1,1,'n', xlim=c(0,3), ylim=c(0,4), xaxt='n', yaxt='n', xlab='', 
			ylab='', xaxs='i', yaxs='i', main="", bty="n")
		rect(0,0,3,4)
		bin.y = 3/nrows	
		start.y.vec = rep(1:nrows*bin.y-(bin.y/2)+0.5, each=4)
			for(i in 1:tot.cn){
				start.x = (i-(floor((i-0.01)/nr)*nr))/nr*1.7 + 1.2 
				start.y = start.y.vec[i] 
				mut.col = ifelse(i>mut$kappa[h], "#00C518", "#FE0D00")
				points(start.x, start.y, bg=mut.col, pch=21, cex=3)
			}
		text(x=c(0.2, 0.2), y=c(1.4,2.6), labels=c("Variant", "Wild-type"), pos=4, font=2)
		points(x=c(0.14, 0.14), y=c(1.4,2.6), pch=22, bg=c("#FE0D00", "#00C518"), cex=2.5)
		lines(x=c(1.3,1.3), y=c(0,14), col="grey80")		
		}
		## Plot VAF
		par(mar=c(2,0,0.5,0.5))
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
			
		## Plot metadata
		par(mar=c(0.5,0,0.5,0.5))
		plot(1,1,'n', xlim=c(0,6), ylim=c(-5,-0.5), xaxt='n', yaxt='n', xlab='', 
			ylab='', xaxs='i', yaxs='i', main="", bty="n")
		rect(0,-5,6,-0.5)
			text(0.2, -1, paste("CN:", ifelse(mut$cn.clonal[h]==1, "clonal", "subclonal")), font=2, adj=0)
			text(0.2, -2, paste("Variant:", ifelse(mut$alpha[h]==1, "clonal", "subclonal")), font=2, adj=0)
			text(0.2, -3, paste0("Tumor fraction mutated: ", round(mut$alpha[h]*100), "%") , font=2, adj=0)
            text(0.2, -4, paste0("Mutation type: ", ifelse(mut$germline[h], "Germline", "Somatic")) , font=2, adj=0)	
	}		
}

