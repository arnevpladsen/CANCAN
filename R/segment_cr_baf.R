#' segment_cr_baf function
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
#' segment_cr_baf(param1, param2)
#' @export

segment_cr_baf = function(cr, baf, thresh.tab, kmin.cr=1, kmin.baf=10, lambda=100, phased.baf=F, 
    subsampling.fragment.length=500, max.gap=NULL, keep.gap.segs=T, flipped.phased.baf.plot.path=NULL){
    comb.seg = as.data.frame(matrix(NA, ncol=3, nrow=0, dimnames=list(NULL, 
        c("chr", "start.pos", "end.pos"))))
    pen.cr = penalty(lambda=lambda, y=cr$cr, x=cr$glob_pos, fold.bounds=c(3,3))
    pen.cr[which(!cr$chr[2:nrow(cr)] == cr$chr[1:(nrow(cr)-1)]) +1] = 0 
    pen.baf = penalty(lambda=lambda, y=baf$mirrored_baf, x=baf$glob_pos, fold.bounds=c(5,5))
    pen.baf[which(!baf$chr[2:nrow(cr)] == baf$chr[1:(nrow(cr)-1)])+1] = 0 
    chrom = unique(cr$chr)
    for(j in 1:length(chrom)){
        r = cr[cr$chr==chrom[j],match(c("pos", 'cr'), colnames(cr))]
        if(is.null(max.gap)){
            pcf2.res = pcf2(r$cr, penalty=pen.cr[cr$chr==chrom[j]])
        } else {
            r.diff = diff(r$pos)
            select.gaps = which(r.diff > max.gap)
            if(!length(select.gaps) > 0){
                pcf2.res = pcf2(r$cr, penalty=pen.cr[cr$chr==chrom[j]])
            } else {
                pen.chr = pen.cr[cr$chr==chrom[j]]
                int.tab = data.frame(start=c(1, select.gaps+1), end=c(select.gaps, nrow(r)))
                pcf2.res = as.data.frame(matrix(NA, nrow=0, ncol=3, dimnames=list(NULL, c("a", "b", "ave"))))
                for(h in 1:nrow(int.tab)){
                    tmp.select = int.tab$start[h]:int.tab$end[h]
                    r.tmp = r[tmp.select, ]
                    pcf2.tmp = pcf2(r.tmp$cr, penalty=pen.chr[tmp.select])
                    pcf2.tmp[,c("a", "b")] = pcf2.tmp[,c("a", "b")] + int.tab$start[h] - 1
                    pcf2.res = rbind(pcf2.res, pcf2.tmp)
                }
            }
        }
        seg = data.frame(start.pos=r$pos[pcf2.res$a], end.pos=r$pos[pcf2.res$b], 
            n.probes=pcf2.res$b-pcf2.res$a+1, mean=pcf2.res$ave   ) 
        chr.seg = as.data.frame(matrix(NA, ncol=3, nrow=0, dimnames=list(NULL, 
            c("chr", "start.pos", "end.pos"))))
        for(k in 1:nrow(seg)){
            sub.baf = baf[baf$chr == chrom[j] & baf$pos >= seg$start.pos[k] & baf$pos <= seg$end.pos[k], ] 
            sub.pen.baf = pen.baf[baf$chr == chrom[j] & baf$pos >= seg$start.pos[k] & baf$pos <= seg$end.pos[k]]
            if(nrow(sub.baf)<=kmin.baf){
                add.seg = data.frame(chr=chrom[j], start.pos=seg$start.pos[k], end.pos=seg$end.pos[k])  
                chr.seg = rbind(chr.seg, add.seg)
            } else {    
                b = sub.baf[, match(c("pos", "mirrored_baf"), colnames(baf))]
                pcf2.res = pcf2(b$mirrored_baf, penalty=sub.pen.baf)
                seg.baf = data.frame(start.pos=b$pos[pcf2.res$a], end.pos=b$pos[pcf2.res$b], mean=pcf2.res$ave)
                if(nrow(seg.baf) <= 1){
                    add.seg = data.frame(chr=chrom[j], start.pos=seg$start.pos[k], end.pos=seg$end.pos[k])  
                    chr.seg = rbind(chr.seg, add.seg)           
                } else {
                    add.seg = data.frame(chr=rep(chrom[j], nrow(seg.baf)), start.pos=seg.baf$start.pos, 
                        end.pos=seg.baf$end.pos)
                    add.seg$start.pos[1] = seg$start.pos[k]
                    add.seg$end.pos[nrow(add.seg)] = seg$end.pos[k]
                    x2 = add.seg[0, ]
                    for(m in 1:(nrow(add.seg)-1)){
                        x2 = rbind(x2, add.seg[m, ])
                        select.cr.gap = which(r$pos > x2$end.pos[nrow(x2)] & r$pos < add.seg$start.pos[m+1])
                        if(length(select.cr.gap>1) & keep.gap.segs==T){
                            x2 = rbind(x2, as.numeric(c(chrom[j], r$pos[select.cr.gap[1]], r$pos[select.cr.gap[length(select.cr.gap)]])))                            
                            # OLD - caused error: x2 = rbind(x2, c(chrom[j], r$pos[select.cr.gap[1]], r$pos[select.cr.gap[length(select.cr.gap)]]))
                        }
                    }
                    add.seg = rbind(x2, add.seg[nrow(add.seg), ])
                    chr.seg = rbind(chr.seg, add.seg)           
                }           
            }
        }
        comb.seg = rbind(comb.seg, chr.seg)
        comb.seg[, c("start.pos")] = as.numeric(comb.seg[, c("start.pos")])
        comb.seg[, c("end.pos")] = as.numeric(comb.seg[, c("end.pos")])
    }
    
    # Define copy ratio level attributes(mean, n, sd) within segments   
    tmp.tab = as.data.frame(matrix(NA, nrow=nrow(comb.seg), ncol=3, 
        dimnames=list(NULL, c("n.cr", "mean.cr", "se.cr"))))
    comb.seg = cbind(comb.seg, tmp.tab)
    for(j in 1:nrow(comb.seg)){
        r = cr[cr$chr == comb.seg$chr[j] & cr$pos >= comb.seg$start.pos[j] & 
            cr$pos <= comb.seg$end.pos[j], match(c("cr"), colnames(cr))]
        r = 2^(r)               
        comb.seg$n.cr[j] = length(r[!is.na(r)])
        comb.seg$mean.cr[j] = round(mean(r, na.rm=T), 8)
        comb.seg$se.cr[j] = round(sd(r, na.rm=T)/(sqrt(comb.seg$n.cr[j])), 8)               
    }
    comb.seg = comb.seg[!comb.seg$n.cr<kmin.cr, ]

    # Define BAF attributes(mean, n, sd) within segments    
    tmp.tab = as.data.frame(matrix(NA, nrow=nrow(comb.seg), ncol=3, 
    dimnames=list(NULL, c("n.baf", "mean.baf", "se.baf"))))
    comb.seg = cbind(comb.seg, tmp.tab)
    baf = subsample_baf(baf, subsampling.fragment.length)
    if(!phased.baf){
        for(j in 1:nrow(comb.seg)){
            # First check for unimodality
            select.b = which(baf$chr == comb.seg$chr[j] & baf$pos >= comb.seg$start.pos[j] & 
                baf$pos <= comb.seg$end.pos[j])
            b = baf$mirrored_baf[select.b]-0.5
            comb.seg$n.baf[j] = length(b)
            if(length(b) < kmin.baf){next}
            tmp.thresh = thresh.tab$thresh[length(which(thresh.tab$n <= length(b)))]
            b = b/quantile(b, 0.9)
            tmp.ratio = length(b[b>0.5])/length((b[b<=0.5]))
            bimodal = tmp.ratio > tmp.thresh
            # Define BAF attributes
            b = baf$baf[select.b]
            if(bimodal){
                val = bimodal_mean_sd(data=b-0.5, mu.range=c(0.01,0.5), sd.range=c(0.01, 0.5))
                comb.seg$mean.baf[j] = round(0.5-val$mu, 5)
                comb.seg$se.baf[j] = round(val$sd/sqrt(length(b)-1), 5)
            } else {
                comb.seg$mean.baf[j] = 0.5
                comb.seg$se.baf[j] = round(sqrt(sum((b-0.5)^2, na.rm=T)/length(b))/sqrt(length(b)-1), 4)
            }   
        }
    } else {
        # Phase - first flip BAF
        n.iterations = 5
        start_plot_baf_flip(n.iterations, plot.path=flipped.phased.baf.plot.path) # update plot.path
        #pen.baf = penalty(lambda=lambda/4, y=baf$baf, x=baf$glob_pos, fold.bounds=c(5,5))
        pen.baf = penalty(lambda=2, y=baf$baf, x=NULL, fold.bounds=c(5,5))
        baf$phased_and_flipped_baf = NA
        for(j in 1:nrow(comb.seg)){
            select.b = which(baf$chr == comb.seg$chr[j] & baf$pos >= comb.seg$start.pos[j] & baf$pos <= comb.seg$end.pos[j])
            if(length(select.b) < 5){ next }
            sub.baf = baf[select.b, ]
            pcf.input = as.data.frame(cbind(pos=sub.baf$pos, baf=sub.baf$baf))
            k = 0
            pcf.res = 0
            while(k != n.iterations){
                k = k+1
                # print(k)
                tmp = pcf2(pcf.input$baf, penalty=pen.baf[select.b])
                if((k > 1 & identical(tmp, pcf.res))){
                    plot_blank(k, n.iterations, plot.path=flipped.phased.baf.plot.path)
                    k = n.iterations
                } else {
                    pcf.res = tmp
                    plot_baf_flip(pcf.input, tmp.seg=tmp, tmp.chr=ifelse(k==1, paste("Chr", comb.seg$chr[j]), ""), plot.path=flipped.phased.baf.plot.path)
                    pcf.input = flip_baf(pcf.res, pcf.input)            
                }
            }   
            baf$phased_and_flipped_baf[select.b] = pcf.input$baf
        }
        dev.off()
        # Define BAF attributes
        sd.per.seg = rep(NA, nrow(comb.seg))
        for(j in 1:nrow(comb.seg)){
            select.b = which(baf$chr == comb.seg$chr[j] & baf$pos >= comb.seg$start.pos[j] & baf$pos <= comb.seg$end.pos[j])
            comb.seg$n.baf[j] = length(select.b)
            if(length(select.b) == 0){ next }
            b = baf$phased_and_flipped_baf[select.b]
            if(length(b) < kmin.baf){next}
            comb.seg$mean.baf[j] = round(mean(b, na.rm=T), 5)
            sd.baf = sd(b, na.rm=T)
            comb.seg$se.baf[j] = round(sd.baf/(sqrt(comb.seg$n.baf[j]-1)), 5)   
            sd.per.seg[j] = sd.baf  
        }
        #ave.sd = sum(sd.per.seg*comb.seg$n.baf, na.rm=T)/sum(comb.seg$n.baf, na.rm=T)
        #old variant: cand.bimodal = which(sd.per.seg > (1.5*ave.sd))
        sd.vec = rep(sd.per.seg, times=comb.seg$n.baf)
        cut.off.sd = quantile(sd.vec, 0.2, na.rm=T) * 1.5
        cand.bimodal = which(sd.per.seg > cut.off.sd)
        if(length(cand.bimodal) > 0){
            for(j in cand.bimodal){
                select.b = which(baf$chr == comb.seg$chr[j] & baf$pos >= comb.seg$start.pos[j] & baf$pos <= comb.seg$end.pos[j])
                if(length(select.b) < kmin.baf){next}
                b = baf$mirrored_baf[select.b]-0.5
                tmp.thresh = thresh.tab$thresh[length(which(thresh.tab$n <= length(b)))]
                br = b/quantile(b, 0.9)
                tmp.ratio = length(br[br>0.5])/length((br[br<=0.5]))
                bimodal = tmp.ratio > tmp.thresh
                # Define BAF attributes
                if(bimodal){
                    b = baf$baf[select.b]
                    val = bimodal_mean_sd(data=b-0.5, mu.range=c(0.01,0.5), sd.range=c(0.01, 0.5))
                    comb.seg$mean.baf[j] = round(0.5-val$mu, 5)
                    comb.seg$se.baf[j] = round(val$sd/sqrt(length(b)-1), 5)                
                }   
            }
        }   
    }
    res = list(cr=cr, baf=baf, comb.seg=comb.seg)
    return(res)
}

