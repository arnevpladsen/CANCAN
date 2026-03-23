#' create_folder_structure function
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
#' create_folder_structure(param1, param2)
#' @export

create_folder_structure = function(results.dir, sample.ids, phase.baf=F){
    if(!dir.exists(results.dir)){
        dir.create(results.dir)
    }
    if(!dir.exists(paste0(results.dir, "/INPUT"))){
        dir.create(paste0(results.dir, "/INPUT"))
    }
    if(!dir.exists(paste0(results.dir, "/INPUT/CR"))){
        dir.create(paste0(results.dir, "/INPUT/CR"))
    }
    if(!dir.exists(paste0(results.dir, "/INPUT/BAF"))){
        dir.create(paste0(results.dir, "/INPUT/BAF"))
    }
    if(!dir.exists(paste0(results.dir, "/INPUT/BAF/NORMAL"))){
        dir.create(paste0(results.dir, "/INPUT/BAF/NORMAL"))
    }    
    if(!dir.exists(paste0(results.dir, "/INPUT/BAF/TUMOR"))){
        dir.create(paste0(results.dir, "/INPUT/BAF/TUMOR"))
    }
    if(!dir.exists(paste0(results.dir, "/INPUT/PHASING")) & phase.baf){
        dir.create(paste0(results.dir, "/INPUT/PHASING"))
    }    
    if(!dir.exists(paste0(results.dir, "/INPUT/MUTATIONS"))){
        dir.create(paste0(results.dir, "/INPUT/MUTATIONS"))
    }
    if(!dir.exists(paste0(results.dir, "/BAF_NORMALIZATION_CENTROID"))){
        dir.create(paste0(results.dir, "/BAF_NORMALIZATION_CENTROID"))
    }
    if(!dir.exists(paste0(results.dir, "/RESULTS"))){
        dir.create(paste0(results.dir, "/RESULTS"))
    }
    for(i in 1:length(sample.ids)){
        if(!dir.exists(paste0(results.dir, "/RESULTS/", sample.ids[i]))){
            dir.create(paste0(results.dir, "/RESULTS/", sample.ids[i]))
        }
    }
}

