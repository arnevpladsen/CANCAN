#' CANCAN_pipeline function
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
#' CANCAN_pipeline(param1, param2)
#' @export

CANCAN_pipeline = function(results.dir, sample.ids, normal.ids=NULL, tumor.cr.files, tumor.af.files, normal.af.files=NULL, normalize.baf=T, centroid.path=NULL, hg, suffix=NULL,
    mut.paths=NULL, iterations=1, gene.specific.cn=F, n.alt.solutions=2, plot.cancan.res=T, plot.mut.gene.res=T, gene.vec=NULL, chr.vec=1:22, thresh.tab=NULL, 
    automatic.error.weights=F, subsampling.fragment.length=500, max.gap=NULL, cr.filter.path=NULL, kmin.cr=1, kmin.baf=10, lambda=100, rho.vec=seq(0.1, 1.1, 0.01),
    psi.vec=seq(1, 7, 0.05), error.weights=c(mu=0,mu0=1,mu1=1), rerun.cancan.skip.segmentation=F, rerun.mut.plots=F, keep.gap.segs=T, continuous.segment=F, phase.baf=F, hap.files=NULL, plot.flipped.phased.baf=F){

    ## Print parameters log
    print_cancan_parameters(results.dir, sample.ids, suffix, tumor.cr.files, tumor.af.files, mut.paths, centroid.path, normalize.baf, iterations, n.alt.solutions, gene.vec, chr.vec, automatic.error.weights, subsampling.fragment.length, max.gap, cr.filter.path, kmin.cr, kmin.baf, lambda, rho.vec, psi.vec, error.weights, keep.gap.segs, continuous.segment)
    
    ## Option to rerun CANCAN without rerunning normalization and segmentation
    if(!rerun.cancan.skip.segmentation){

        ## 1 Load reference genome
        if(hg=="grch37"){
            grch37.chrom.start.end = get("grch37.chrom.start.end", envir = asNamespace("CANCAN"))
            #data(grch37.chrom.start.end)
            hg = grch37.chrom.start.end            
            if(gene.specific.cn | plot.mut.gene.res){
                grch37.genes = get("grch37.genes", envir = asNamespace("CANCAN")) 
                #data(grch37.genes)
                gene.ref = grch37.genes
            } else {
                gene.ref = NULL
            }    
        } else if(hg=="grch38"){
            grch38.chrom.start.end = get("grch38.chrom.start.end", envir = asNamespace("CANCAN"))
            #data(grch38.chrom.start.end)
            hg = grch38.chrom.start.end
            if(gene.specific.cn | plot.mut.gene.res){
                grch38.genes = get("grch38.genes", envir = asNamespace("CANCAN"))
                #data(grch38.genes)
                gene.ref = grch38.genes
            } else {
                gene.ref = NULL
            }
        }
        
        ## 2 Create folder structure
        create_folder_structure(
            results.dir = results.dir, 
            sample.ids = sample.ids,
            phase.baf = phase.baf
            )
        
        ## 3 Make tau normalization centroid
        if(normalize.baf){
            baf.paths = paste0(results.dir, "/RESULTS/", sample.ids, "/", sample.ids, "_cancan_baf_normalized.rds")   
            if(is.null(centroid.path)){
                make_tau_centroid(
                    normal.af.files = normal.af.files, 
                    tumor.af.files = tumor.af.files, 
                    output.path = paste0(results.dir, "/BAF_NORMALIZATION_CENTROID/cancan_tau_centroid.rds"), 
                    plot.dir = paste0(results.dir, "/BAF_NORMALIZATION_CENTROID"), 
                    normal.ids = normal.ids, 
                    tumor.ids = sample.ids,
                    chr.vec = chr.vec
                )
                centroid.path = paste0(results.dir, "/BAF_NORMALIZATION_CENTROID/cancan_tau_centroid.rds")
            }    
        } else {
            baf.paths = paste0(results.dir, "/RESULTS/", sample.ids, "/", sample.ids, "_cancan_baf_raw.rds")
        }    
        
        ## 4 Format and normalize tumor allele frequencies using the tau normalization centroid
        normalize_baf(
            tumor.af.files = tumor.af.files, 
            centroid.path = centroid.path, 
            output.dir = results.dir,
            tumor.ids = sample.ids, 
            hg = hg, 
            tumor.cr.files = tumor.cr.files, 
            normalize.baf = normalize.baf,
            chr.vec = chr.vec,
            phase.baf = phase.baf, 
            hap.files = hap.files
            )

        ## 5 Perform segmentation
        cancan_segment(
            tumor.cr.files = tumor.cr.files, 
            baf.paths = baf.paths, 
            output.dir = results.dir, 
            tumor.ids = sample.ids, 
            hg = hg,
            chr.vec = chr.vec,
            thresh.tab = thresh.tab,
            subsampling.fragment.length = subsampling.fragment.length,
            max.gap = max.gap,
            cr.filter.path = cr.filter.path,
            kmin.cr=1,
            kmin.baf=10, 
            lambda = lambda,
            keep.gap.segs = keep.gap.segs,
            phased.baf=phase.baf,
            flipped.phased.baf.plot.paths = ifelse(plot.flipped.phased.baf, paste0(results.dir, "/RESULTS/", sample.ids, "/", sample.ids, "_flipped_phased_baf.pdf"), NULL)
            )
    }

    if(!rerun.mut.plots){
        
        ## 6 Run CANCAN
            run_cancan(
            seg.paths = paste0(results.dir, "/RESULTS/", sample.ids, "/", sample.ids, "_cancan_segments.rds"),
            tumor.ids = sample.ids,
            output.dir = results.dir,
            mut.paths = mut.paths,
            gene.specific.cn = gene.specific.cn,  
            hg = hg,
            rho.vec = rho.vec,
            psi.vec = psi.vec, 
            iterations = iterations, 
            gene.ref = gene.ref,
            error.weights = error.weights,
            suffix = suffix,
            n.alt.solutions=n.alt.solutions,
            chr.vec = chr.vec,
            automatic.error.weights = automatic.error.weights,
            continuous.segment = continuous.segment
            )

        ## 7 Plot CANCAN results
        if(plot.cancan.res){
            plot_cancan(
                cancan.res.paths = paste0(results.dir, "/RESULTS/", sample.ids, "/", sample.ids, ifelse(is.null(suffix), "", suffix), "_cancan.rds"),
                plot.dirs = paste0(results.dir, "/RESULTS/", sample.ids),
                tumor.ids = sample.ids,
                suffix = suffix,
                hg = hg,
                seg.paths = paste0(results.dir, "/RESULTS/", sample.ids, "/", sample.ids, "_cancan_segments.rds"),
                n.alt.solutions = n.alt.solutions,
                chr.vec = chr.vec
                )
        }
    }

    ## 8 Plot mutations and gene-specific CN
    if(plot.mut.gene.res){
        plot_cancan_gene_mut(
            cancan.res.paths = paste0(results.dir, "/RESULTS/", sample.ids, "/", sample.ids, ifelse(is.null(suffix), "", suffix), "_cancan.rds"),
            seg.paths = paste0(results.dir, "/RESULTS/", sample.ids, "/", sample.ids, "_cancan_segments.rds"), 
            plot.dirs = paste0(results.dir, "/RESULTS/", sample.ids), 
            tumor.ids = sample.ids, 
            hg = hg, 
            gene.ref = gene.ref, 
            gene.vec = gene.vec, 
            n.alt.solutions = n.alt.solutions
            )
    }
}

