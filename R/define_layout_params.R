#' define_layout_params function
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
#' define_layout_params(param1, param2)
#' @export

define_layout_params = function(detailed.plot=T, mark.subclonal.segments=T, iterations=1){
    if(detailed.plot){
        layout.mat = matrix(c(rep(1:6, each=5)), ncol=5, byrow=T)
        for(i in 1:iterations){
            layout.mat = rbind(layout.mat, matrix(c(1,2,5,6,7,3,4,5,6,7)+max(layout.mat), ncol=5, byrow=T))
        }   
        height.vec = c(0.8,1.5,1.5,2.4,1.2,0.8,rep(c(2.5, 2.5), iterations))
        width.vec = c(2,0.7,4,1,1.5)		
    } else {
        layout.mat = matrix(rep(1:4, each=6), ncol=6, byrow=T)
        layout.mat = rbind(layout.mat, rep(c(5,6), each=3))
        layout.mat = rbind(layout.mat, rep(c(7,8,9), each=2))
        height.vec = c(1,1.5,2,0.8,6,4)
    }
    layout.param = list(layout.mat=layout.mat, height.vec=height.vec, width.vec=width.vec)
    return(layout.param)	
}

