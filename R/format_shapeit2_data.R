#' format_shapeit2_data function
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
#' format_shapeit2_data(param1, param2)
#' @export

format_shapeit2_data = function(sample.ids, shapeit2.dir, output.dir, chr=1:22){
    samp.path = list.files(shapeit2.dir, pattern=".sample", full.names=T)[1]
    samp.tab = read.table(samp.path, header=T, sep=" ")
    samp.vec = samp.tab[-1, 1]
    file.paths = list.files(shapeit2.dir, pattern=".haps", full.names=T)
    for(i in 1:length(sample.ids)){
        print(paste("Formatting phased data for sample:", sample.ids[i]))
        s = which(samp.vec == sample.ids[i])
        if(length(s)==0){next}
        hap.tab = as.data.frame(matrix(NA, nrow=0, ncol=6, dimnames=list(NULL, c("chr", "pos", "ref", "alt", "a0", "a1"))))
        for(j in 1:length(chr)){
            print(paste("Chromosome", j))
            hap.path = file.paths[grep(paste0("chr", j, ".haps"), file.paths)]
            tmp.hap = read.table(hap.path, header=F)
            chr.tab = data.frame(chr=tmp.hap[,1], pos=tmp.hap[,3], ref=tmp.hap[,4], alt=tmp.hap[,5], a0=tmp.hap[, (s*(2-1)+5)], a1=tmp.hap[, (s*(2)+5)])
            chr.tab = chr.tab[which(!chr.tab[,5] == chr.tab[,6]), ]
            hap.tab = rbind(hap.tab, chr.tab)
        }
        output.path = paste0(output.dir, "/", sample.ids[i], "_cancan_shapeit2_data.txt")
        write.table(hap.tab, output.path, quote=F, sep="\t", row.names=F, col.names=T)
    }
}

#
