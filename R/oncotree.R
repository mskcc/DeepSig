#' Convert OncoTree Code into Cancer Type
#' @param onco OncoTree code (case-insensitive).
#' @return A supported model identifier, such as \code{gct} or \code{breast}.
#' @examples
#' oncoTree('SEM')
#' oncoTree('nsgct')
#' 
#' @export
oncoTree <- function(onco){
  
  tissue.map <- c(
    'CNS/Brain' = 'cns',
    'Lymphoid' = 'pancancer',
    'Head and Neck' = 'head_neck',
    'Bone' = 'pancancer',
    'Myeloid' = 'pancancer',
    'Soft Tissue' = 'pancancer',
    'Ovary/Fallopian Tube' = 'ovary',
    'Breast' = 'breast',
    'Bowel' = 'colorect',
    'Kidney' = 'kidney',
    'Lung' = 'nsclc',
    'Cervix' = 'pancancer',
    'Eye' = 'pancancer',
    'Skin' = 'skin',
    'Uterus' = 'uterus',
    'Peritoneum' = 'pancancer',
    'Penis' = 'pancancer',
    'Biliary Tract' = 'pancancer',
    'Thyroid' = 'pancancer',
    'Pancreas' = 'pancreas',
    'Bladder/Urinary Tract' = 'bladder',
    'Peripheral Nervous System' = 'pancancer',
    'Vulva/Vagina' = 'pancancer',
    'Testis' = 'pancancer',
    'Liver' = 'liver',
    'Other' = 'pancancer',
    'Esophagus/Stomach' = 'pancancer',
    'Pleura' = 'pancancer',
    'Thymus' = 'pancancer',
    'Ampulla of Vater' = 'pancancer',
    'Prostate' = 'prostate',
    'Adrenal Gland' = 'pancancer')
  
  codes <- system.file('extdata', 'oncotree.json', package = 'DeepSig')
  x <- jsonlite::fromJSON(codes)
  onco <- toupper(onco)
  flag <- match(onco, x$code)
  if(is.na(flag)) stop(paste0(onco, ' not in Oncotree codes'))
  model <- unname(tissue.map[x$tissue[flag]])

  germ.cell <- c('BGCT', 'OGCT', 'NSGCT', 'VGCT', 'EGCT', 'SEM')
  if(onco %in% germ.cell | x$parent[flag] %in% germ.cell){
    model <- 'gct'
  } else if(onco == 'CSCLC'){
    model <- 'sclc'
  }
  
  if(is.na(model)) stop(paste0('No model mapping for OncoTree code ', onco))
  return(model)
  
}
