#' qc_cr_pon function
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
#' qc_cr_pon(param1, param2)
#' @export

qc_cr_pon = function(pon.norm.dir, scaled.cr.dir, qc.dir, plot.dir, samp.ids=NULL){
    
    #   1 Define general parameters
    cr.files = list.files(pon.norm.dir)
    if(is.null(samp.ids)){
        samp.ids = paste0("samp_", 1:length(cr.files))
    }

    #   2 Scale and split each copy ratio file 
    for(i in 1:length(cr.files)){
        file.name = paste0(pon.norm.dir, cr.files[i])
        cr.tab = read.table(file.name, header=T, comment.char="@")
        colnames(cr.tab) = c("chr", "start", "end", "cr")
        cr.tab$chr = sub("chr", "", cr.tab$chr)
        cr.tab$cr = 2^cr.tab$cr
        cr.tab$cr = round(cr.tab$cr/mean(cr.tab$cr, na.rm=T), 6)
        chr = unique(cr.tab$chr)
        for(j in chr){
            tmp.tab = cr.tab[cr.tab$chr==j, ]
            out.path = paste0(scaled.cr.dir, substr(cr.files[i], 1, nchar(cr.files[i])-4), "_chr", j, ".rds")
            saveRDS(tmp.tab, out.path)
        }
    }

    #   3 Calculate mean copy number and variance across each region, chr by chr
    file.name = paste0(pon.norm.dir, cr.files[1])
    cr.tab = read.table(file.name, header=T, comment.char="@")
    colnames(cr.tab) = c("chr", "start", "end", "cr")
    cr.tab$chr = sub("chr", "", cr.tab$chr)  
    cr.vec = paste0(cr.tab$chr, "_", cr.tab$start)
    mean.vec = rep(NA, length(cr.vec))
    names(mean.vec) = cr.vec
    se.vec = mean.vec
    for(i in 1:length(chr)){
        print(i)
        tmp.tab = readRDS(paste0(scaled.cr.dir, substr(cr.files[1], 1, nchar(cr.files[1])-4), "_chr", chr[i], ".rds"))
        probe.names = paste0(tmp.tab$chr, "_", tmp.tab$start)
        cr.chr = as.data.frame(matrix(NA, ncol=nrow(tmp.tab), nrow=length(cr.files), dimnames=list(samp.ids, probe.names)))
        for(j in 1:length(cr.files)){
            cr.tab = readRDS(paste0(scaled.cr.dir, substr(cr.files[j], 1, nchar(cr.files[j])-4), "_chr", chr[i], ".rds"))
            cr.chr[j, ] = cr.tab$cr
        }
        mean.vec[match(probe.names, cr.vec)] = apply(cr.chr, 2, function(x) mean(x, na.rm=T))
        se.vec[match(probe.names, cr.vec)] = apply(cr.chr, 2, function(x) sqrt(var(x, na.rm=T)))
    }
    saveRDS(mean.vec, paste0(qc.dir, "mean_copy_ratio_pon.rds"))
    saveRDS(se.vec, paste0(qc.dir, "standard_error_copy_ratio_pon.rds"))

    #   4 Plot 
    # Distribution of copy ratios across panel of normals
        print("Plotting distribution of normalized copy ratios in panel of normals")
        plot.path = paste0(plot.dir, "Copy_ratios_normalized_PoN.pdf")
        pdf(plot.path, width=22, height=12)
        par(mfrow=c(3, 1), mar=c(1,3,1,2))
        #n.samp = ncol(norm.tab.sub)
        n.bars = 9
        n.cr.per.bar = 80
        for(i in 1:length(chr)){
            print(i)
            tmp.tab = readRDS(paste0(scaled.cr.dir, substr(cr.files[1], 1, nchar(cr.files[1])-4), "_chr", chr[i], ".rds"))
            probe.names = paste0(tmp.tab$chr, "_", tmp.tab$start)
            cr.chr = as.data.frame(matrix(NA, ncol=nrow(tmp.tab), nrow=length(cr.files), dimnames=list(samp.ids, probe.names)))
            for(j in 1:length(cr.files)){
                cr.tab = readRDS(paste0(scaled.cr.dir, substr(cr.files[j], 1, nchar(cr.files[j])-4), "_chr", chr[i], ".rds"))
                cr.chr[j, ] = cr.tab$cr
            }
            for(h in 1:n.bars){
                select.cr = (n.cr.per.bar*(h-1)+1):(pmin(n.cr.per.bar*h, ncol(cr.chr))) 
                tmp.tab = cr.chr[, select.cr]
                tmp.low.ci = apply(tmp.tab, 2, function(x) quantile(x, 0.05, na.rm=T))
                tmp.upper.ci = apply(tmp.tab, 2, function(x) quantile(x, 0.95, na.rm=T))
                plot(1,1, type="n", xlim=c(0, n.cr.per.bar+1), ylim=c(0,2), ylab='BAF', xlab='', xaxt='n')	
                abline(h=1, col="blue")
                abline(h=c(0.5, 1.5), col="grey80", lwd=0.5)
                for(j in 1:ncol(tmp.tab)){
                    quant = quantile(tmp.tab[,j], c(0.25, 0.5, 0.75), na.rm=T)
                    lines(rep(j, 2), c(tmp.low.ci[j], tmp.upper.ci[j]), col='green', lwd=4, lend=1)
                    rect(xleft=j-0.25, xright=j+0.25, ybottom=quant[1], ytop=quant[3], col="lightblue")
                    lines(c(j-0.25, j+0.25), rep(quant[2], 2))
                    points(rep(j, nrow(tmp.tab)), tmp.tab[, j], pch=16, cex=0.5)
                    points(j, quant[2], col='red', pch=16)
                    text(j, 0.05, label=colnames(tmp.tab)[j], srt=90, cex=0.3)
                }			
            }
        }
        dev.off()

    # Distribution of copy ratios for subset of target with the highest copy ratio
        plot.path = paste0(plot.dir, "Copy_ratios_normalized_PoN_sorted_by_high_cr.pdf")
        pdf(plot.path, width=22, height=12)
        par(mfrow=c(3, 1), mar=c(1,3,1,2))
        #n.samp = ncol(norm.tab.sub)
        n.bars = 9
        n.cr.per.bar = 80
        for(i in 1:length(chr)){
            print(i)
            tmp.tab = readRDS(paste0(scaled.cr.dir, substr(cr.files[1], 1, nchar(cr.files[1])-4), "_chr", chr[i], ".rds"))
            probe.names = paste0(tmp.tab$chr, "_", tmp.tab$start)
            cr.chr = as.data.frame(matrix(NA, ncol=nrow(tmp.tab), nrow=length(cr.files), dimnames=list(samp.ids, probe.names)))
            for(j in 1:length(cr.files)){
                cr.tab = readRDS(paste0(scaled.cr.dir, substr(cr.files[j], 1, nchar(cr.files[j])-4), "_chr", chr[i], ".rds"))
                cr.chr[j, ] = cr.tab$cr
            }
            mean.vec = apply(cr.chr, 2, function(x) mean(x, na.rm=T))
            cr.chr = cr.chr[, order(mean.vec, decreasing=T)]

            for(h in 1:n.bars){
                select.cr = (n.cr.per.bar*(h-1)+1):(pmin(n.cr.per.bar*h, ncol(cr.chr))) 
                tmp.tab = cr.chr[, select.cr]
                tmp.low.ci = apply(tmp.tab, 2, function(x) quantile(x, 0.05, na.rm=T))
                tmp.upper.ci = apply(tmp.tab, 2, function(x) quantile(x, 0.95, na.rm=T))
                plot(1,1, type="n", xlim=c(0, n.cr.per.bar+1), ylim=c(0,2), ylab='BAF', xlab='', xaxt='n')	
                abline(h=1, col="blue")
                abline(h=c(0.5, 1.5), col="grey80", lwd=0.5)
                for(j in 1:ncol(tmp.tab)){
                    quant = quantile(tmp.tab[,j], c(0.25, 0.5, 0.75), na.rm=T)
                    lines(rep(j, 2), c(tmp.low.ci[j], tmp.upper.ci[j]), col='green', lwd=4, lend=1)
                    rect(xleft=j-0.25, xright=j+0.25, ybottom=quant[1], ytop=quant[3], col="lightblue")
                    lines(c(j-0.25, j+0.25), rep(quant[2], 2))
                    points(rep(j, nrow(tmp.tab)), tmp.tab[, j], pch=16, cex=0.5)
                    points(j, quant[2], col='red', pch=16)
                    text(j, 0.05, label=colnames(tmp.tab)[j], srt=90, cex=0.3)
                }			
            }
        }
        dev.off()

    # Distribution of copy ratios for subset of target with the lowest copy ratio
        plot.path = paste0(plot.dir, "Copy_ratios_normalized_PoN_sorted_by_low_cr.pdf")
        pdf(plot.path, width=22, height=12)
        par(mfrow=c(3, 1), mar=c(1,3,1,2))
        #n.samp = ncol(norm.tab.sub)
        n.bars = 9
        n.cr.per.bar = 80
        for(i in 1:length(chr)){
            print(i)
            tmp.tab = readRDS(paste0(scaled.cr.dir, substr(cr.files[1], 1, nchar(cr.files[1])-4), "_chr", chr[i], ".rds"))
            probe.names = paste0(tmp.tab$chr, "_", tmp.tab$start)
            cr.chr = as.data.frame(matrix(NA, ncol=nrow(tmp.tab), nrow=length(cr.files), dimnames=list(samp.ids, probe.names)))
            for(j in 1:length(cr.files)){
                cr.tab = readRDS(paste0(scaled.cr.dir, substr(cr.files[j], 1, nchar(cr.files[j])-4), "_chr", chr[i], ".rds"))
                cr.chr[j, ] = cr.tab$cr
            }
            mean.vec = apply(cr.chr, 2, function(x) mean(x, na.rm=T))
            cr.chr = cr.chr[, order(mean.vec)]

            for(h in 1:n.bars){
                select.cr = (n.cr.per.bar*(h-1)+1):(pmin(n.cr.per.bar*h, ncol(cr.chr))) 
                tmp.tab = cr.chr[, select.cr]
                tmp.low.ci = apply(tmp.tab, 2, function(x) quantile(x, 0.05, na.rm=T))
                tmp.upper.ci = apply(tmp.tab, 2, function(x) quantile(x, 0.95, na.rm=T))
                plot(1,1, type="n", xlim=c(0, n.cr.per.bar+1), ylim=c(0,2), ylab='BAF', xlab='', xaxt='n')	
                abline(h=1, col="blue")
                abline(h=c(0.5, 1.5), col="grey80", lwd=0.5)
                for(j in 1:ncol(tmp.tab)){
                    quant = quantile(tmp.tab[,j], c(0.25, 0.5, 0.75), na.rm=T)
                    lines(rep(j, 2), c(tmp.low.ci[j], tmp.upper.ci[j]), col='green', lwd=4, lend=1)
                    rect(xleft=j-0.25, xright=j+0.25, ybottom=quant[1], ytop=quant[3], col="lightblue")
                    lines(c(j-0.25, j+0.25), rep(quant[2], 2))
                    points(rep(j, nrow(tmp.tab)), tmp.tab[, j], pch=16, cex=0.5)
                    points(j, quant[2], col='red', pch=16)
                    text(j, 0.05, label=colnames(tmp.tab)[j], srt=90, cex=0.3)
                }			
            }
        }
        dev.off()

    # Distribution of copy ratios for subset of target with the highest variance in copy ratio
        plot.path = paste0(plot.dir, "Copy_ratios_normalized_PoN_sorted_by_high_variance.pdf")
        pdf(plot.path, width=22, height=12)
        par(mfrow=c(3, 1), mar=c(1,3,1,2))
        #n.samp = ncol(norm.tab.sub)
        n.bars = 9
        n.cr.per.bar = 80
        for(i in 1:length(chr)){
            print(i)
            tmp.tab = readRDS(paste0(scaled.cr.dir, substr(cr.files[1], 1, nchar(cr.files[1])-4), "_chr", chr[i], ".rds"))
            probe.names = paste0(tmp.tab$chr, "_", tmp.tab$start)
            cr.chr = as.data.frame(matrix(NA, ncol=nrow(tmp.tab), nrow=length(cr.files), dimnames=list(samp.ids, probe.names)))
            for(j in 1:length(cr.files)){
                cr.tab = readRDS(paste0(scaled.cr.dir, substr(cr.files[j], 1, nchar(cr.files[j])-4), "_chr", chr[i], ".rds"))
                cr.chr[j, ] = cr.tab$cr
            }
            #mean.vec = apply(cr.chr, 2, function(x) mean(x, na.rm=T))
            se.vec = apply(cr.chr, 2, function(x) sqrt(var(x, na.rm=T)))
            cr.chr = cr.chr[, order(se.vec, decreasing=T)]

            for(h in 1:n.bars){
                select.cr = (n.cr.per.bar*(h-1)+1):(pmin(n.cr.per.bar*h, ncol(cr.chr))) 
                tmp.tab = cr.chr[, select.cr]
                tmp.low.ci = apply(tmp.tab, 2, function(x) quantile(x, 0.05, na.rm=T))
                tmp.upper.ci = apply(tmp.tab, 2, function(x) quantile(x, 0.95, na.rm=T))
                plot(1,1, type="n", xlim=c(0, n.cr.per.bar+1), ylim=c(0,2), ylab='BAF', xlab='', xaxt='n')	
                abline(h=1, col="blue")
                abline(h=c(0.5, 1.5), col="grey80", lwd=0.5)
                for(j in 1:ncol(tmp.tab)){
                    quant = quantile(tmp.tab[,j], c(0.25, 0.5, 0.75), na.rm=T)
                    lines(rep(j, 2), c(tmp.low.ci[j], tmp.upper.ci[j]), col='green', lwd=4, lend=1)
                    rect(xleft=j-0.25, xright=j+0.25, ybottom=quant[1], ytop=quant[3], col="lightblue")
                    lines(c(j-0.25, j+0.25), rep(quant[2], 2))
                    points(rep(j, nrow(tmp.tab)), tmp.tab[, j], pch=16, cex=0.5)
                    points(j, quant[2], col='red', pch=16)
                    text(j, 0.05, label=colnames(tmp.tab)[j], srt=90, cex=0.3)
                }			
            }
        }
        dev.off()
}

