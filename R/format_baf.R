#' format_baf function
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
#' format_baf(param1, param2)
#' @export

format_baf = function(baf.path, subsampling.fragment.length=NULL, hg, chr.vec=1:22){
    baf = readRDS(baf.path)
    baf = convert_glob_pos(baf, hg)
    baf$mirrored_baf = baf$baf
    baf = baf[!is.na(baf$baf), ]
    baf$mirrored_baf[baf$mirrored_baf < 0.5] = 1 - baf$mirrored_baf[baf$mirrored_baf < 0.5]
    baf = baf[baf$chr %in% chr.vec, ]
    if(!is.null(subsampling.fragment.length)){
        chrom = unique(baf$chr)
        subsamp.baf = baf[0, ]
        for(j in 1:length(chrom)){
            sub.baf = baf[baf$chr == chrom[j], ]
            sel.subs = which(diff(sub.baf$pos) < subsampling.fragment.length)
            del.var = c()
            while(length(sel.subs)>0){
                tmp.var = sel.subs[1]
                tmp.del = which(sub.baf$pos > sub.baf$pos[tmp.var] & 
                    sub.baf$pos < sub.baf$pos[tmp.var]+subsampling.fragment.length)
                del.var = c(del.var, tmp.del)
                sel.subs = sel.subs[!sel.subs %in% c(tmp.var, del.var)]
            }
            if(length(del.var)==0){
                subsamp.baf = rbind(subsamp.baf, sub.baf)			
            } else {
                subsamp.baf = rbind(subsamp.baf, sub.baf[-del.var, ])
            }
            
        }
        baf = subsamp.baf
    }
    return(baf)
}

