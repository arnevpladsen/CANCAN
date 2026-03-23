#' cn_mut function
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
#' cn_mut(param1, param2)
#' @export

cn_mut = function(mut, cancan.res, chr.vec=1:22){
    mut = mut[mut$chr %in% chr.vec, ]
    as.cn = cancan.res[["as.cn"]]
    rho = cancan.res[["purity"]]
    seg.error = cancan.res[["seg.error"]]
    mut$total.cn = NA
    mut$cn.clonal = 0
    for(i in 1:nrow(mut)){
        select.seg = which(as.cn$chr == mut$chr[i] & as.cn$start.pos <= mut$start[i] & as.cn$end.pos >= mut$start[i])
        if(length(select.seg)>0){
            mut$total.cn[i] = as.cn$total.cn[select.seg]
            mut$cn.clonal[i] = as.cn$cn.clonal[select.seg]
        }
    }
    mut = mut[!is.na(mut$total.cn) & mut$vaf>0, ]
    cn.mut = mut_count(vaf=mut$vaf, cn=mut$total.cn, rho, germ=mut$germline)
    mut = cbind(mut, cn.mut)
    return(mut)
}

