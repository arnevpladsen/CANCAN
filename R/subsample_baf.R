#' subsample_baf function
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
#' subsample_baf(param1, param2)
#' @export

subsample_baf = function(baf, subsampling.fragment.length){
	chrom = unique(baf$chr)
	subsamp.baf = baf[0, ]
	for(j in 1:length(chrom)){
	#		print(chrom[j])
		sub.baf = baf[baf$chr == chrom[j], ]
		sel.subs = which(diff(sub.baf$pos) < subsampling.fragment.length)
		sel.dels = 1
		while(length(sel.dels)>0){
			sel.dels = which(diff(sel.subs)>1)
			if(length(sel.dels>0)){
				sub.baf = sub.baf[-sel.subs[sel.dels], ]
				sel.subs = which(diff(sub.baf$pos) < subsampling.fragment.length)
			}
		}
		subsamp.baf = rbind(subsamp.baf, sub.baf)
	}
	baf = subsamp.baf
	return(baf)
}

