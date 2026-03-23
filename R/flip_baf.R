#' flip_baf function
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
#' flip_baf(param1, param2)
#' @export

flip_baf = function(pcf.res, pcf.input){
	select.flip = which(pcf.res$ave > 0.5)
	if(length(select.flip)>0){
	for(h in select.flip){
		tmp.select = pcf.res$a[h]:pcf.res$b[h]
		pcf.input$baf[tmp.select] = 1-pcf.input$baf[tmp.select]
		}
	}
	return(pcf.input)
}

