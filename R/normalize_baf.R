#' normalize_baf function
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
#' normalize_baf(param1, param2)
#' @export

normalize_baf = function(tumor.af.files, centroid.path, output.dir, tumor.ids=NULL, hg=NULL, tumor.cr.files=NULL, normalize.baf=T, chr.vec=1:22, phase.baf=F, hap.files=NULL ){
    #	Normalize BAF values
    if(normalize.baf){
        tau.centroid = readRDS(centroid.path)
    }
    n.files = length(tumor.af.files)
    if(is.null(tumor.ids)){
        tumor.ids = paste0("tumor_", 1:n.files)
    }
    print("Normalizing tumor allele frequencies")
    for(i in 1:n.files){
        print(paste("Sample", i, "of", n.files, "-", tumor.ids[i]))
        file.name = tumor.af.files[i]
        # Raw BAF
        rd.tab = format_af(tumor.af.files[i])
        output.path = paste0(output.dir, "/RESULTS/", tumor.ids[i], "/", tumor.ids[i], "_cancan_baf_raw.rds")
        saveRDS(rd.tab, output.path)
        # Normalizzed BAF
        if(normalize.baf){
            rd.tab = rd.tab[rownames(rd.tab) %in% names(tau.centroid), ]
            b.allele.rd = rd.tab$alt_count
            a.allele.rd = rd.tab$ref_count
            tau = tau.centroid[match(rownames(rd.tab), names(tau.centroid))]
            rd.tab$baf = round(b.allele.rd / (tau*a.allele.rd + b.allele.rd), 5)
            output.path = paste0(output.dir, "/RESULTS/", tumor.ids[i], "/", tumor.ids[i], "_cancan_baf_normalized.rds")
            saveRDS(rd.tab, output.path)
        } 
        # Phase BAF
        if(phase.baf){
                baf.path = paste0(output.dir, "/RESULTS/", tumor.ids[i], "/", tumor.ids[i], ifelse(normalize.baf, "_cancan_baf_normalized.rds", "_cancan_baf_raw.rds"))
                baf = readRDS(baf.path)  
                hap = read.table(hap.files[i], header=T, sep="\t")
                rownames(hap) = paste0(hap$chr, "_", hap$pos, "_", hap$ref, "_", hap$alt)
	            shared.snps = intersect(rownames(hap), rownames(baf))

                baf = baf[rownames(baf) %in% shared.snps, ]

                baf$a0 = hap$a0[match(rownames(baf), rownames(hap))]
                baf$a1 = hap$a1[match(rownames(baf), rownames(hap))]
                phased.baf = rep(NA, nrow(baf))
                phased.baf[baf$a1==1] = baf$baf[baf$a1==1]
                phased.baf[baf$a1==0] = 1 - baf$baf[baf$a1==0]
                baf$baf = phased.baf
                baf = baf[, !colnames(baf) %in% c("a0", "a1")]
                output.path = paste0(output.dir, "/RESULTS/", tumor.ids[i], "/", tumor.ids[i], "_cancan_baf_phased.rds")
                saveRDS(baf, output.path)
        }
    }	

    #	Compare raw BAF values vs filtered and normalized/phased BAF values
    if(normalize.baf | phase.baf){
        print("Plotting raw vs normalized allele frequencies")
        hg = hg[hg$chr %in% chr.vec, ]
        for(i in 1:n.files){
            # Copy ratio
            cr = read.table(tumor.cr.files[i], header=T)
            cr$pos = round((cr$start + cr$end)/2)
            cr = convert_glob_pos(cr, hg)
            # Raw baf
            raw.baf.path = paste0(output.dir, "/RESULTS/", tumor.ids[i], "/", tumor.ids[i], "_cancan_baf_raw.rds")
            raw.baf = readRDS(raw.baf.path)
            raw.baf = convert_glob_pos(raw.baf, hg)
            # Normalized baf
            norm.baf.path = paste0(output.dir, "/RESULTS/", tumor.ids[i], "/", tumor.ids[i], ifelse(phase.baf, "_cancan_baf_phased.rds", "_cancan_baf_normalized.rds"))
            norm.baf = readRDS(norm.baf.path)
            norm.baf = convert_glob_pos(norm.baf, hg)
            # Plot
            plot.path = paste0(output.dir, "/RESULTS/", tumor.ids[i], "/", tumor.ids[i], "_raw_vs_normalized_baf.png")
            plot_copy(cr, raw.baf, norm.baf, hg, tumor.ids[i], plot.path, chr.vec=chr.vec, phase.baf=phase.baf)
        }	
    }
}

