#' cancan_segment function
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
#' cancan_segment(param1, param2)
#' @export

cancan_segment = function(tumor.cr.files, baf.paths, output.dir, tumor.ids, hg, kmin.cr=1, kmin.baf=10, lambda=100, cr.filter.path=NULL, subsampling.fragment.length=500, max.gap=NULL, suffix=NULL, chr.vec=1:22, thresh.tab=NULL, keep.gap.segs=T, phased.baf=F, flipped.phased.baf.plot.paths=NULL){
	if(is.null(thresh.tab)){
    		thresh.tab <- get("thresh.tab", envir = asNamespace("CANCAN"))
    }
    n.files = length(tumor.cr.files)	
    if(kmin.baf<5){
        print("Too low kmin.baf. Minimum value of kmin.baf is 5. kmin.baf is set to 5.")
        kmin.baf = 5
    }
    print("Segmenting:")
    for(i in 1:n.files){
        print(paste("Sample", i, "of", n.files, "-", tumor.ids[i]))
        cr = read.table(tumor.cr.files[i], header=T)
        cr = format_cr(cr, hg, cr.filter.path=cr.filter.path, chr.vec=chr.vec)
        baf = format_baf(baf.paths[i], subsampling.fragment.length=100, hg=hg, chr.vec=chr.vec)	
        comb.seg = segment_cr_baf(cr, baf, thresh.tab, kmin.cr=kmin.cr, kmin.baf=kmin.baf, lambda=lambda, 
        subsampling.fragment.length=subsampling.fragment.length, max.gap=max.gap, keep.gap.segs=keep.gap.segs, 
        phased.baf=phased.baf, flipped.phased.baf.plot.path=flipped.phased.baf.plot.paths[i])            
        output.path = paste0(output.dir, "/RESULTS/", tumor.ids[i], "/", tumor.ids[i], ifelse(is.null(suffix), "", suffix), "_cancan_segments.rds")
        saveRDS(comb.seg, output.path)	
        # Make plots
        plot.path = paste0(output.dir, "/RESULTS/", tumor.ids[i], "/", tumor.ids[i], ifelse(is.null(suffix), "", suffix), "_baf_unimodality_test.pdf")
        plot_baf_segmentation(cr, baf, comb.seg[["comb.seg"]], file.name=plot.path)
        plot.path = paste0(output.dir, "/RESULTS/", tumor.ids[i], "/", tumor.ids[i], ifelse(is.null(suffix), "", suffix), "_segmented_cr_baf.png")
        plot_segments(cr, baf, comb.seg[["comb.seg"]], hg, tumor.ids[i], file.name=plot.path, chr.vec=chr.vec)			  
    }	
}

