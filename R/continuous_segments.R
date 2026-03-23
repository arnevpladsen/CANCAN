#' continuous_segments function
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
#' continuous_segments(param1, param2)
#' @export

continuous_segments = function(seg, hg){
	chr = unique(seg$chr)
	cont.seg = as.data.frame(matrix(NA, nrow=0, ncol=ncol(seg), dimnames=list(NULL, colnames(seg))))
	for(i in chr){
		sub.seg = subset(seg, chr==i)
		sub.seg$start.pos[1] = 1
		sub.seg$end.pos[nrow(sub.seg)] = hg$end.pos[hg$arm=="q" & hg$chr==i]
		if(nrow(sub.seg) > 1){
			sub.seg$end.pos[1:(nrow(sub.seg)-1)] = round((sub.seg$end.pos[1:(nrow(sub.seg)-1)] + 
				sub.seg$start.pos[2:nrow(sub.seg)])/2)
			sub.seg$start.pos[2:nrow(sub.seg)] = sub.seg$end.pos[1:(nrow(sub.seg)-1)] + 1
		}
		cont.seg = rbind(cont.seg, sub.seg)			
	}
	return(cont.seg)
}
	
