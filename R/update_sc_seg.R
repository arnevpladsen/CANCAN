#' update_sc_seg function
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
#' update_sc_seg(param1, param2)
#' @export

update_sc_seg = function(sc.seg, seg.error, pval.thresh=0.01, iter, max.fraq.sc=0.5, iter.fraq.sc=0.1){
    p.seg = as.matrix(seg.error[,c("pval.mu", "pval.mu0", "pval.mu1")])
    pval.thresh.vec = apply(p.seg, 2, function(x) pval.thresh/length(which(!is.na(x))))
    names(pval.thresh.vec) = colnames(p.seg) = c("mu", "mu0", "mu1")
    p.seg[sc.seg==1] = NA
    seg.length = seg.error$end.pos-seg.error$start.pos+1
    seg.l = seg.length/sum(seg.length)
    for(i in 1:length(pval.thresh.vec)){
        p.tab = data.frame(seg.order=order(p.seg[,i]), pval=p.seg[,i][order(p.seg[,i])])
        p.tab = p.tab[p.tab$pval < pval.thresh.vec[i] & !is.na(p.tab$pval), ]
        if(nrow(p.tab)==0){next}
        p.tab$cum.length = sum(seg.l[sc.seg[,i]==1]) + cumsum(seg.l[p.tab$seg.order])
        p.tab = p.tab[p.tab$cum.length < iter.fraq.sc*(iter) & p.tab$cum.length < max.fraq.sc, ]
        if(nrow(p.tab)==0){next}
        sc.seg[p.tab$seg.order ,i] = 1
    }
    return(sc.seg)
}

