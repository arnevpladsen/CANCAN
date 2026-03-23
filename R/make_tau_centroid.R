#' make_tau_centroid function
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
#' make_tau_centroid(param1, param2)
#' @export

make_tau_centroid = function(normal.af.files, tumor.af.files, output.path, plot.dir="", normal.ids=NULL, tumor.ids=NULL, min.samp.het=5, chr.vec=1:22){
    #	Define all heterozygous snps in normal set
    chr = chr.vec	
    if(is.null(normal.ids)){
        normal.ids = paste0("normal_", 1:length(normal.af.files))
    }	
    n.files = length(normal.af.files)
    het.list = rep(list(c()), length(chr))
    names(het.list) = chr
    for(i in 1:n.files){
        baf.tab = read.table(normal.af.files[i], header=T)
        for(j in 1:length(chr)){
            sub.tab = baf.tab[baf.tab$chr==chr[j], ]	
            het.var = paste0(sub.tab$chr, "_", sub.tab$pos, "_", 
                sub.tab$ref, "_", sub.tab$alt)
            het.list[[j]] = unique(c(het.list[[j]], het.var))	
        }
    }
        
    #	Define filter criteria and final selection of snps in normalization centroid
    columns.filter.tab = c("median_baf", "mean_baf", "ci_mean_95_lower", "ci_mean_95_upper", "sd_baf")
    f.tab = as.data.frame(matrix(NA, nrow=0, ncol=n.files))
    germline.plot.list = list()
    n.snps.per.bar = 80
    n.bars.per.plot = 3
    max.snps.plot = n.snps.per.bar * n.bars.per.plot * 3
    norm.tab.sub = matrix(NA, ncol=n.files, nrow=0, dimnames=list(NULL, normal.ids))
    dist.tab.sub = as.data.frame(matrix(NA, nrow=0, ncol=5))
    print("Extract allele frequencies for heterozygous SNPs in panel of normals")
    for(i in 1:length(chr)){
        print(paste("Chr", chr[i]))
        # Extract allele frequencies for heterozygous SNPs
        het.var = het.list[[i]]
        if(length(het.var)==0){next}
        var.pos = substr(het.var, 
            unlist(lapply(gregexpr("_", het.var), function(x) x[1])) + 1, 
            unlist(lapply(gregexpr("_", het.var), function(x) x[2])) - 1)
        het.var = het.var[order(as.numeric(var.pos))]
        norm.tab = matrix(NA, ncol=n.files, nrow=length(het.var), dimnames=list(het.var, normal.ids))
        for(j in 1:n.files){		
            baf.tab = read.table(normal.af.files[j], header=T)
            sub.tab = baf.tab[baf.tab$chr==chr[i], ]
            if(nrow(sub.tab)==0){next}
            het.var = paste0(sub.tab$chr, "_", sub.tab$pos, "_", 
                sub.tab$ref, "_", sub.tab$alt)
            sub.tab$baf = round(sub.tab$alt_count/(sub.tab$ref_count + 
                sub.tab$alt_count), 5)
            norm.tab[match(het.var, rownames(norm.tab)), j] = sub.tab$baf
        }
        n.het = apply(norm.tab, 1, function(x) length(which(!is.na(x))) )
        select.pon = which(n.het >= min.samp.het)
        norm.tab = norm.tab[select.pon, ]		
        # Extract distribution parameters for each SNP
        filter.tab = as.data.frame(matrix(NA, nrow=nrow(norm.tab), ncol=length(columns.filter.tab), 
            dimnames=list(rownames(norm.tab), columns.filter.tab)))
        filter.tab$median_baf = round(apply(norm.tab, 1, function(x) median(x, na.rm=T)), 5)
        filter.tab$mean_baf = round(apply(norm.tab, 1, function(x) mean(x, na.rm=T)), 5)
        filter.tab$ci_mean_95_lower = apply(norm.tab, 1, function(x) mean(x, na.rm=T) - 
            1.96*(sd(x, na.rm=T) / sqrt(length(which(!is.na(x))))) )
        filter.tab$ci_mean_95_upper = apply(norm.tab, 1, function(x) mean(x, na.rm=T) + 
            1.96*(sd(x, na.rm=T) / sqrt(length(which(!is.na(x))))) )
        filter.tab$sd_baf = apply(norm.tab, 1, function(x) sd(x, na.rm=T))
        f.tab = rbind(f.tab, filter.tab)

        # Define paramaters and a subset of SNPs to be included in the plot
        subset.snps = 1:pmin(nrow(norm.tab), max.snps.plot)	
        norm.tab.sub = rbind(norm.tab.sub, norm.tab[subset.snps, ])
        dist.tab.sub = rbind(dist.tab.sub, filter.tab[subset.snps, ])
    }

    # Apply quality filters for SNPs to be included in the normalization centroid
    all.snps.min.5 = rownames(f.tab)
    exclude.filter.1 =which(		
        (f.tab$median_baf > 0.6 | f.tab$median_baf < 0.4) 
        )
    exclude.filter.2 = which(		
        f.tab$sd_baf > 2*median(f.tab$sd_baf, na.rm=T)
        )
    combined.filter = unique(c(exclude.filter.1, exclude.filter.2))
    f.tab = f.tab[-combined.filter, ]
    final.snp.selection = rownames(f.tab)
    rd.tab.alt = matrix(NA, ncol=n.files, nrow=length(final.snp.selection), 
        dimnames=list(final.snp.selection, normal.ids))
    rd.tab.ref = rd.tab.alt
    for(i in 1:n.files){
        rd.tab = read.table(normal.af.files[i], header=T)
        rownames(rd.tab) = paste0(rd.tab$chr, "_", rd.tab$pos, "_", 
                rd.tab$ref, "_", rd.tab$alt)
        rd.tab.alt[, i] = round(rd.tab$alt_count[match(rownames(rd.tab.alt), rownames(rd.tab))], 5)
        rd.tab.ref[, i] = round(rd.tab$ref_count[match(rownames(rd.tab.ref), rownames(rd.tab))], 5)
    }
    tau.centroid = round(apply(rd.tab.alt, 1, function(x) sum(x, na.rm=T)) / apply(rd.tab.ref, 1, function(x) sum(x, na.rm=T)), 5)
    print("Saving tau centroid (.rds file)")
    saveRDS(tau.centroid, output.path)


    # Plot distribution of heterozygous snps in germline
    print("Plotting distribution of heterozygous SNPs in panel of normals")
    plot.path = paste0(plot.dir, "/Allele_frequencies_germline.pdf")
    pdf(plot.path, width=22, height=12)
    par(mfrow=c(n.bars.per.plot, 1), mar=c(1,3,1,2))
    n.samp = ncol(norm.tab.sub)
    n.bars = ceiling(nrow(norm.tab.sub)/(n.snps.per.bar))
    for(h in 1:n.bars){
        select.snps = (n.snps.per.bar*(h-1)+1):(pmin(n.snps.per.bar*h, nrow(norm.tab.sub))) 
        tmp.tab = as.data.frame(matrix(norm.tab.sub[select.snps, ], nrow=length(select.snps), 
            dimnames=list(rownames(norm.tab.sub)[select.snps], colnames(norm.tab.sub))))
        tmp.low.ci = dist.tab.sub$ci_mean_95_lower[select.snps]
        tmp.upper.ci = dist.tab.sub$ci_mean_95_upper[select.snps]
        plot(1,1, type="n", xlim=c(0, n.snps.per.bar+1), ylim=c(0,1), ylab='BAF', xlab='', xaxt='n')	
        abline(h=0.5, col="blue")
        abline(h=c(0.2, 0.3, 0.4, 0.6, 0.7, 0.8), col="grey80", lwd=0.5)
        snp.var = rownames(tmp.tab)
        for(j in 1:nrow(tmp.tab)){
            quant = quantile(tmp.tab[j, ], c(0.25, 0.5, 0.75), na.rm=T)
            rect(xleft=j-0.25, xright=j+0.25, ybottom=quant[1], ytop=quant[3], col="lightblue")
            lines(c(j-0.25, j+0.25), rep(quant[2], 2))
            lines(rep(j, 2), c(tmp.low.ci[j], tmp.upper.ci[j]), col='green', lwd=4, lend=1)
            points(rep(j, n.samp), tmp.tab[j, ], pch=16, cex=0.5)
            points(j, quant[2], col='red', pch=16)
            text(j, 0.05, label=snp.var[j], srt=90, cex=0.3)
        }			
    }
    dev.off()

    #	Plot how many SNPs are kept after filtering and removing SNPs that are not part of tau centroid
    print("Plotting how many SNPs are kept after filtering and removing SNPs that are not overlapping tau centroid")
    plot.path = paste0(plot.dir, "/Report_filtered_snps.pdf")
    pdf(plot.path)
    plot(0.2,1, type='n', xlim=c(0.2,2), ylim=c(0,2), xaxt='n', yaxt='n', xlab='', ylab='', 
            main='', bty='n')
    text(0.2, 1.8, labels=paste("Total number of SNPs, heterozygous in >= 5 samples:", 
        length(all.snps.min.5)), pos=4)
    text(0.2, 1.5, labels=paste("Total number of SNPs excluded by filter 1:", 
        length(exclude.filter.1)), pos=4)
    text(0.2, 1.2, labels=paste("Total number of SNPs excluded by filter 2:", 
        length(exclude.filter.2)), pos=4)
    text(0.2, 0.9, labels=paste("Total number of SNPs excluded by both filters combined:", 
        length(combined.filter)), pos=4)
    text(0.2, 0.6, labels=paste("Total number of SNPs in final normalization centroid:", 
        length(final.snp.selection)), pos=4)
    dev.off()

    #	Make plots of number of snps available per patient dependent on filter option.
    n.files = length(tumor.af.files)
    if(is.null(tumor.ids)){
        tumor.ids = paste0("tumor_", 1:n.files)
    }
    het.tab = as.data.frame(matrix(NA, nrow=3, ncol=n.files, dimnames=list(c("tot", "min5", "cent"), 
        tumor.ids)))
    for(i in 1:n.files){
        baf.tab = read.table(tumor.af.files[i], header=T)
        het.var = paste0(baf.tab$chr, "_", baf.tab$pos, "_", 
            baf.tab$ref, "_", baf.tab$alt)
        het.tab[1,i] = length(het.var)
        het.tab[2,i] = length(which(het.var %in% all.snps.min.5))
        het.tab[3,i] = length(which(het.var %in% final.snp.selection))
    }
    n.samp.per.bar = 30
    n.bars = ceiling(n.files/n.samp.per.bar)
    plot.path = paste0(plot.dir, "/SNPs_per_sample.pdf") 
    pdf(plot.path, width=20, height=n.bars*4)
    par(mfrow=c(n.bars,1), mar=c(6,5,1,2))
    max.het = max(het.tab, na.rm=T)
    for(i in 1:n.bars){
        select.samps = 1:n.samp.per.bar + (i-1)*n.samp.per.bar
        select.samps = select.samps[select.samps <= n.files]
        #tmp.tab = het.tab[, select.samps]
        plot(1,1, type="n", xlim=c(0, n.samp.per.bar+1.5), ylim=c(0,max.het*1.05), ylab='Number of SNPs', 
            xlab='', xaxt='n', yaxs='i')
        abline(h=seq(5000, 100000, 5000), col="grey80")
        for(j in select.samps){
            x = j - ((i-1)*n.samp.per.bar)
            rect(xleft=x-0.25, xright=x+0.25, ybottom=0, ytop=het.tab[1,j], col="#D91438")
            rect(xleft=x-0.25, xright=x+0.25, ybottom=0, ytop=het.tab[2,j], col="#0583F2")		
            rect(xleft=x-0.25, xright=x+0.25, ybottom=0, ytop=het.tab[3,j], col="#218C03")		
            axis(1, 1:length(select.samps), colnames(het.tab)[select.samps], las=2, col.axis="grey60", cex.axis=0.4)
        }
    
        if(i == 1){
            legend("topright", legend=c("All SNPs", "SNPs in unfiltered centroid", 
                "SNPs in filtered centroid"), fill=c("#D91438", "#0583F2", "#218C03"), bty="n")	
        }	
    }
    dev.off()
}

