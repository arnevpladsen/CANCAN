#' start_plot_baf_flip function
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
#' start_plot_baf_flip(param1, param2)
#' @export

start_plot_baf_flip = function(n.iterations, plot.path=NULL){
    if(!is.null(plot.path)){        
        pdf(file=plot.path, width=15, height=n.iterations*3)
        par(mfrow=c(n.iterations, 1))
    }
}

