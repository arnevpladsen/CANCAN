#' find_all_local_minima function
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
#' find_all_local_minima(param1, param2)
#' @export

find_all_local_minima = function(er.mat, n.start.psi=10, n.start.rho=10){ 
    #er.mat = er.mat[rownames(er.mat)<=1, ]     # Perform optimal search  first including solutions with rho >100%, exclude these after
    n.start.rho=min(n.start.rho, nrow(er.mat)) 
    n.start.psi=min(n.start.psi, ncol(er.mat))
    d.psi = floor(ncol(er.mat)/(n.start.psi))
    start.psi = cumsum(rep(d.psi, n.start.psi))-round(d.psi/2)
    d.rho = floor(nrow(er.mat)/(n.start.rho))
    start.rho = cumsum(rep(d.rho, n.start.rho))-round(d.rho/2)
    local.minima = as.data.frame( matrix(NA, nrow=0, ncol=3, dimnames=(list(NULL, c("rho", "psi", "error")))) )
    for(i in start.psi){
        for(j in start.rho){						
            x = i
            y = j
            minima.found = F
            while(!minima.found){
                bottom.pad = length(which(y+(1:2)<=nrow(er.mat)))
                top.pad = length(which(y-(1:2)>=1))
                right.pad = length(which(x+(1:2)<=ncol(er.mat)))
                left.pad = length(which(x-(1:2)>=1))
                local.mat = er.mat[(y-top.pad):(y+bottom.pad) , (x-left.pad):(x+right.pad)]
                local.x = left.pad+1
                local.y = top.pad+1
                new.min.n = which(local.mat == min(local.mat))[1]
                new.local.x = ceiling(new.min.n/(top.pad + 1 + bottom.pad))
                new.local.y =  round(((new.min.n/(top.pad + 1 + bottom.pad)) - floor((new.min.n/(top.pad + 1 + 
                    bottom.pad))-0.01))*(top.pad + 1 + bottom.pad))
                delta.x = new.local.x - local.x
                delta.y = new.local.y - local.y
                x = x + delta.x
                y = y + delta.y
                if(delta.x==0 & delta.y==0){
                    minima.found = TRUE
                    local.minima = rbind(local.minima, 
                        as.numeric(c(rownames(er.mat)[y], colnames(er.mat)[x], er.mat[y,x]))) 
                } 
            }		
        }
    }
    colnames(local.minima) = c("rho", "psi", "error")
    solutions = apply(local.minima, 1, function(x) paste0(x[1], "-", x[2], "-", x[3]))
    local.minima = local.minima[match(unique(solutions), solutions), ]
    local.minima = local.minima[order(local.minima$error), ]
    #local.minima = local.minima[local.minima$rho<=1, ]
    return(local.minima)
}

