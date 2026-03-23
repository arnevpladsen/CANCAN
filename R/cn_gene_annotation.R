#' cn_gene_annotation function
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
#' cn_gene_annotation(param1, param2)
#' @export

cn_gene_annotation = function(as.cn, gene.tab, chr.vec=1:22){
    gene.cn = cbind(gene.tab, start.pos.segment=NA, end.pos.segment=NA, 
        minor.cn=NA, major.cn=NA, total.cn=NA, cn.clonal=NA)
    colnames(gene.cn)[2:3] = c("start.pos.gene", "end.pos.gene")
    gene.cn.dupl = gene.cn[0, ]
    for(i in 1:nrow(as.cn)){
        # genes starting within segment, crossing over to next segment
        select.genes = which(gene.cn$chr == as.cn$chr[i] &
            gene.cn$start.pos.gene > as.cn$start.pos[i] &
            gene.cn$start.pos.gene < as.cn$end.pos[i] &
            gene.cn$end.pos.gene > as.cn$end.pos[i])
        if(length(select.genes)>0){
            gene.cn[select.genes, 6:11] = as.cn[i, 2:7]	
        }
        # genes within segment
        select.genes = which(gene.cn$chr == as.cn$chr[i] &
            gene.cn$start.pos.gene > as.cn$start.pos[i] &
            gene.cn$end.pos.gene < as.cn$end.pos[i])
        if(length(select.genes)>0){
            gene.cn[select.genes, 6:11] = as.cn[i, 2:7]	
        }
        # genes spanning previous and current segment - these are copied
        select.genes = which(gene.cn$chr == as.cn$chr[i] &
            gene.cn$start.pos.gene < as.cn$start.pos[i] &
            gene.cn$end.pos.gene > as.cn$start.pos[i])	
        if(length(select.genes)>0){
            tmp.cn.dupl = gene.cn[select.genes, ]
            tmp.cn.dupl[, 6:11] = as.cn[i, 2:7]
            gene.cn.dupl = rbind(gene.cn.dupl, tmp.cn.dupl)
        }
    }
    gene.cn = rbind(gene.cn, gene.cn.dupl)
    aut.tab = gene.cn[gene.cn$chr %in% 1:22, ]
    aut.tab = aut.tab[order(as.numeric(aut.tab$chr), aut.tab$start.pos.gene), ]
    sex.tab = gene.cn[gene.cn$chr %in% c("X", "Y"), ]
    sex.tab = sex.tab[order(sex.tab$chr, sex.tab$start.pos.gene), ]
    gene.cn = rbind(aut.tab, sex.tab)
    return(gene.cn)
}
		
