#' plot_blank function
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
#' plot_blank(param1, param2)
#' @export

	plot_blank = function(k, n.iterations, plot.path=NULL){
        if(!is.null(plot.path)){
            while(k <= n.iterations){
                plot(-1, -1, type="n", xaxt="n", yaxt="n", xlab="", ylab="", xaxs='i', yaxs='i', main="", bty="n")  
                k = k+1
            }
        }
    }














































































