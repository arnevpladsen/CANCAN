#' plot_chr_mut function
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
#' plot_chr_mut(param1, param2)
#' @export

plot_chr_mut = function(start.frag, end.frag, y.coor=1, color='red', focal.interval=2*10^7){	
	thresh=focal.interval*0.04
	rad = seq(0,90,18)/180*pi	
	x = cos(rad)
	y = sin(rad)
	frag.l = end.frag-start.frag+1 
	half.height = 0.4
	sf = frag.l*0.4 
	sf = ifelse(sf>thresh, thresh, sf)
	x.left = start.frag + (-x+1)*sf
	x.right = end.frag-sf + x*sf 	
	y.rad = 0.1 * (sf/thresh) 
	y.left.upper = y.coor - 0.5 + y * y.rad + 0.4 - y.rad 
	y.left.lower = y.coor - 0.5 - y * y.rad - 0.4 + y.rad 
	x.p = c(x.left, rev(x.right), x.right, rev(x.left))
	y.p = c(y.left.upper, rev(y.left.upper), y.left.lower, rev(y.left.lower))		
	polygon(x.p, y.p, col=color, border="grey60")
}

