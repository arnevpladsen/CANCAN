#' convert_glob_seg function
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
#' convert_glob_seg(param1, param2)
#' @export

convert_glob_seg = function(tab, hg){
	chr.end = hg[-which(hg$arm == "p"), -c(2,3)]
	chr.end$add.glob = cumsum(c(0, chr.end$end.pos[-nrow(chr.end)]))
	tab$glob.start.pos = tab$start.pos + chr.end$add.glob[match(tab$chr, chr.end$chr)]
	tab$glob.end.pos = tab$end.pos + chr.end$add.glob[match(tab$chr, chr.end$chr)]
	return(tab)
}

