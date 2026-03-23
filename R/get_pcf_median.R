#' get_pcf_median function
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
#' get_pcf_median(param1, param2)
#' @export

get_pcf_median = function(pcf.res, pcf.input){
	pcf.res$median = NA
	for(h in 1:nrow(pcf.res)){
		select.seg = which(pcf.input[,1] >= pcf.res$start.pos[h] & 
			pcf.input[,1] <= pcf.res$end.pos[h])
		pcf.res$median[h] = median(pcf.input[,2][select.seg], na.rm=T)			
	}
	return(pcf.res)
}	

