load_coverage_info <- function(bigwigFiles = NULL){
  
  if (is.null(bigwigFiles)) {
    ATAC_bigwig_dir = "~/Projects/ATAC_current/2.Results/preprocess/filterd_bams/filtered_coverage/Processed/bigWigAverage/"
    message(sprintf("Load ATAC-seq bigwigs from: %s",ATAC_bigwig_dir))
    bigwigFiles <- list.files(ATAC_bigwig_dir,pattern = "bigwig",full.names = T)
    names(bigwigFiles) <- c("Cercariae","Egg","Miracidium","Sporocyst")
    sample_order <-  c("Egg","Miracidium","Sporocyst","Cercariae")
    coverage_info <- load_BigWig(file_path = bigwigFiles[c(2:4,1)],file_name = sample_order)
  }else{
    coverage_info <- load_BigWig(file_path = bigwigFiles,file_name = names(bigwigFiles))
  }
  return(coverage_info)
}


get_fixed_peaks <- function(peak_gr,chrom_sizes,up_stream = 5000,down_stream = 5000){
  peaks.fixed <- peak_gr %>%
    dplyr::mutate(width = end - start) %>%
    dplyr::mutate(center = start + round(width / 2, digits = 0),
                  peak = rownames(.)) %>%
    dplyr::left_join(chrom_sizes, by = "seqnames") %>% # 将染色体大小合并到data.frame
    dplyr::mutate(flank_up = pmax(center - up_stream, 1), # 确保不小于0
                  flank_down = pmin(center + down_stream, size)) %>% # 确保不超过染色体长度
    dplyr::select(seqnames, flank_up, flank_down, strand,center,peak)
  
  colnames(peaks.fixed) <- c('seqnames', 'start',   'end','strand','centet','peak')
  return(peaks.fixed)
}

get_gene_loci <- function(gene_id,txdb = txdb_sjv3){
  loci_df <- AnnotationDbi::select(txdb,
         keys = gene_id,
         columns = c("GENEID", "TXID", "TXCHROM", "TXSTART", "TXEND"),
         keytype = "GENEID")
  loci <- paste0(unique(loci_df$TXCHROM),":",
                 min(c(loci_df$TXSTART,loci_df$TXEND)),"-",
                 max(c(loci_df$TXSTART,loci_df$TXEND)))
  loci
}

get_gene_loci_flank <- function(loci,chrom_sizes,up_stream = 5000,down_stream = 5000){
  flank_df <- as(loci,"GRanges") %>% 
    as.data.frame() %>% 
    dplyr::left_join(chrom_sizes, by = "seqnames") %>%
    dplyr::mutate(flank_up = pmax(start - up_stream, 1), # 确保不小于0
                  flank_down = pmin(end + down_stream, size)) # 确保不超过染色体长度
    
  flank_loci <- paste0(flank_df$seqnames,":",flank_df$flank_up,"-",flank_df$flank_down)
  flank_loci
}




plot_track_loci <- function(coverage_info,
                       loci,
                       sample_order,
                       marker_peak,
                       transcript_anno,
                       p_loci = NULL,
                       col_pal = ArchR::paletteDiscrete(values = sample_order),
                       style = 'style_1',...){
  p1 <- coverage_vis_region(coverage_table = coverage_info,region = as(loci,'GRanges'),
                            sample_order = sample_order,col_pal = col_pal,style = style,...)
  
  p3 <- transcript_vis_region(gene_anno = transcript_anno,region = as(loci,'GRanges'),
                              display_by = 'gene',show_name = 'gene_id',style = style)
  
  p1 <- p1 + theme(axis.title.x = element_blank(),
                   axis.text.x = element_text(size = 8)
  )
  p3 <- p3 + theme(axis.line.x = element_blank(),
                   axis.text.x = element_text(size = 8))
  
  if (length(marker_peak) < 1) {
    p <- list(p1, p3)
    if (!is.null(p_loci)) {
      p <- lapply(p, function(x){
        highlight_region(gg_object = x,
                       start = p_loci$start,
                       end = p_loci$end)
      })
    }
    return(wrap_plots(p, ncol = 1, heights = c(0.618, 0.1)))
  }
  
  p2 <- feature_vis_region(features = marker_peak,region = as(loci,'GRanges'),
                           col_pal = c("#D51F26","#272E6A","#208A42"),style = style) + 
    theme(axis.line.x = element_blank(),
          axis.ticks.x = element_blank(),
          axis.text.x = element_blank(),
          axis.title.x = element_blank())
  
  p <- list(p1,p2,p3)
  if (!is.null(p_loci)) {
    p <- lapply(p, function(x){
      highlight_region(gg_object = x,
                       start = p_loci$start,
                       end = p_loci$end)
    })
  }
  
  wrap_plots(p,ncol = 1,heights = c(0.618,0.08,0.1))
  
}



scplot_track_loci <- function(coverage_info,
                            loci,
                            sample_order,
                            marker_peak,
                            transcript_anno,
                            p_loci = NULL,
                            col_pal = ArchR::paletteDiscrete(values = sample_order),
                            style = 'style_1',
                            Nostrip = TRUE){
  p1 <- coverage_vis_region(coverage_table = coverage_info,region = as(loci,'GRanges'),
                            sample_order = sample_order,col_pal = col_pal,style = style)
  
  p2 <- feature_vis_region(features = marker_peak,region = as(loci,'GRanges'),
                           col_pal = c("#D51F26","#272E6A","#208A42"),style = style)
  
  p3 <- transcript_vis_region(gene_anno = transcript_anno,region = as(loci,'GRanges'),
                              display_by = 'gene',show_name = 'gene_id',style = style)
  
  p1 <- p1 + theme(axis.title.x = element_blank(),
                   axis.ticks.x = element_blank(),
                   axis.text.x = element_blank(),
                   # 
                   legend.position = 'none',
                   axis.title.y = element_blank(),
                   plot.margin = unit( c(0,0,0,0) , units = "lines" )
  )
  if (Nostrip) {
    p1 <- p1 + theme(strip.text.y = element_blank() ,
                     strip.background = element_blank())
  }
  p2 <- p2 + theme(axis.line.x = element_blank(),
                   axis.ticks.x = element_blank(),
                   axis.text.x = element_blank(),
                   axis.title.x = element_blank(),
                   legend.position = 'none',
                   axis.title.y = element_blank(),plot.margin = unit( c(0,0,0,0) , units = "lines" ))
  p3 <- p3 + theme(axis.line.x = element_blank(),
                   axis.text.x = element_blank(),
                   axis.ticks = element_blank(),
                   axis.title.y = element_blank(),plot.margin = unit( c(0,0,0,0) , units = "lines" )
  )
  p <- list(p1,p2,p3)
  if (!is.null(p_loci)) {
    p <- lapply(p, function(x){
      highlight_region(gg_object = x,
                       start = p_loci$start,
                       end = p_loci$end)
    })
  }
  wrap_plots(p,ncol = 1,heights = c(0.618,0.05,0.0618))
}

plot_track_gene <- function(gene_id,
                            sample_order =  c("Egg","Miracidium","Sporocyst","Cercariae"),
                            coverage_info = NULL,
                            transcript_anno = NULL,
                            marker_peak = NULL,
                            txdb = txdb_sjv3,
                            chrom_sizes = NULL,
                            up_stream = 5000,down_stream = 5000,
                            p_loci = NULL,
                            col_pal = NULL,
                            style = 'style_1',
                            plot_type = 'scatac',...){
  if (is.null(coverage_info)) {
    coverage_info <- load_coverage_info()
  }
  if(is.null(transcript_anno)){
    transcript_anno <- rtracklayer::import("/home/shycheng/genome/Schitosoma_jp/reName_chr/sjaV3_Hu/annotation/genes.gtf")
  }
  if(is.null(marker_peak)){
    bulk_peaksinfo <- read.csv(file.path("~/Projects/ATAC_current/2.Results/Results_202410/",
                                         sprintf("Figure5/Tables/MergePeak_%s_combinedInfo.tsv","CPM")),sep = '\t')
    
    marker_peak <- makeGRangesFromDataFrame(dplyr::select(bulk_peaksinfo,c("seqnames",  "start",    "end","peak_name")),
                                            keep.extra.columns = T)
  }
  if(is.null(col_pal)){
    col_pal <- ArchR::paletteDiscrete(values = sample_order)
  }
  
  if (is.null(chrom_sizes)) {
    chrom_sizes <- read.table("/home/shycheng/genome/Schitosoma_jp/reName_chr/sjaV3_Hu/genome_fasta/genome.fa.size")
    colnames(chrom_sizes) <- c('seqnames','size')
  }
  
  loci <- get_gene_loci(gene_id,txdb)
  loci_flank <- get_gene_loci_flank(loci,chrom_sizes,up_stream,down_stream)
  marker_peak <- marker_peak[marker_peak %over% GRanges(loci_flank)]
  
  if (plot_type == 'scatac') {
    p <- scplot_track_loci(coverage_info,
                           loci_flank,
                           sample_order,
                           marker_peak,
                           transcript_anno,
                           p_loci = p_loci,
                           col_pal = col_pal,
                           style = style,...)
  }else{
    p <- plot_track_loci(coverage_info,
                         loci_flank,
                         sample_order,
                         marker_peak,
                         transcript_anno,
                         p_loci = p_loci,
                         col_pal = col_pal,
                         style = style,...)
  }
  p
}

# usage: plot_track_gene("Sjc_0001267")



write_GrangelstTofa <- function(granges_list,
                                output_dir,
                                BSgenome = BSgenome.Sjp.NCBI.sjV4){
  if(!dir.exists(output_dir)){
    dir.create(output_dir,recursive = T)
  }
  
  fasta_dir <- file.path(output_dir,"fasta")
  bed_dir <- file.path(output_dir,"bed")
  dir.create(fasta_dir,recursive = T,showWarnings = F)
  dir.create(bed_dir,recursive = T,showWarnings = F)
  
  message("Writing peaks to fasta and bed files...")
  granges_list %>% 
    lapply(function(x){ 
      if (dim(as.data.frame(x))[1]>= 1  ) {
        as.data.frame(x) %>% 
          dplyr::select(seqnames,start,end)
      }else{
        return(NULL)
      }
    }) %>% 
    purrr::walk2(names(.),function(x,cls){
      tryCatch({      # export bed file
        message("Process ",cls)
        write.table(x,file.path(bed_dir,sprintf("Peaks_%s.bed",cls)),quote = F,sep = '\t',row.names = F,col.names = F)
        # export fasta file
        # get fasta sequence from BSgenome according to seqnames and start and end  & add name header
        fasta_seq <- BSgenome::getSeq(BSgenome,x$seqnames,start = x$start,end = x$end)
        names(fasta_seq) <- paste0(">",x$seqnames,":",x$start,"-",x$end)
        # write fasta file
        Biostrings::writeXStringSet(fasta_seq,file.path(fasta_dir,sprintf("Peaks_%s.fa",cls)))},
        error = function(e){
          sprintf("Error with:%s",cls)
        })
    })
  message("Peaks writing completed. files are in ",output_dir)
}



library(rrvgo)
revigo <- function(go_res,
                   n=50, 
                   p_cutoff = 0.05,
                   orgdb= "org.Sjaponicum.eg.db"
) {
  res <- lapply(c("BP","CC","MF"), function(ont){
    # Initialize default return values
    reducedTerms <- NULL
    bp_top <- NULL
    
    # Check if GOList exists and has the ontology
    if (!is.null(go_res$GOList) && !is.null(go_res$GOList[[ont]])) {
      bp <- as.data.frame(go_res$GOList[[ont]])
      
      if(nrow(bp) >= 1) {
        bp_top <- filter(bp, p.adjust < p_cutoff)
        
        if(nrow(bp_top) > 0) {
          tryCatch({
            simMatrix <- calculateSimMatrix(bp_top$ID, 
                                            keytype = "GENEID",
                                            orgdb = orgdb,
                                            ont = ont,
                                            method = "Rel")
            
            scores <- setNames(-log10(bp_top$qvalue), bp_top$ID)
            reducedTerms <- reduceSimMatrix(simMatrix,
                                            scores,
                                            threshold = 0.7, 
                                            keytype = "GENEID",
                                            orgdb = orgdb)
            
            bp_top <- bp_top[bp_top$ID %in% reducedTerms$parent, ]
            bp_top <- top_n(bp_top, n, -p.adjust)
          }, error = function(e) {
            message(sprintf("Error in %s: %s", ont, e$message))
          })
        }
      }
    } else {
      message(sprintf("No GO terms found for ontology: %s", ont))
    }
    
    return(list(reducedTerms = reducedTerms, bp_top = bp_top))
  })
  names(res) <- c("BP","CC","MF")
  return(res)
}

create_combined_treemaps <- function(GO_res, 
                                     #stg,
                                     ncol = 3,
                                     nrow = 3,
                                     #order = c(3,2,1,6,5,4,9,8,7),
                                     output_file,
                                     width = 10, 
                                     height = 10,
                                     fontsize.title = 10) {
  # Create PDF with specific dimensions
  pdf(output_file, width = width, height = height)
  
  # Set up grid layout with smaller margins
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(nrow, ncol, 
                                             widths = unit(rep(0.1, 3), "null"),
                                             heights = unit(rep(0.1, 3), "null")),
                        gp = gpar(fontsize = 10)))
  
  #GO_res <- GO_res[[stg]][order]
  # Plot each quadrant
  clusters <- names(GO_res)
  for(i in 1:length(clusters)) {
    # Calculate row and column positions
    row <- ceiling(i/nrow)
    col <- ((i-1) %% ncol) + 1
    
    # Create viewport for this plot with minimal margins
    vp <- viewport(layout.pos.row = row, 
                   layout.pos.col = col,
                   width = 1.05,  # Reduced from 1 to 0.9 to create margins
                   height = 1.05, # Reduced from 1 to 0.9 to create margins
                   # Add margin parameters
                   just = c("center", "center")) 
    pushViewport(vp)
    
    # Create title based on quadrant number
    quadrant_title <- paste0("Clusters ",clusters[i] )
    if(i <= length(clusters)) {
      x <- GO_res[[clusters[i]]]
      
      # Try to plot available ontology (BP, MF, or CC)
      tryCatch({
        if (!is.null(x$BP$reducedTerms)) {
          treemap::treemap(x$BP$reducedTerms,
                           index = c("parentTerm", "term"),
                           vSize = "score",
                           type = "index",
                           title = quadrant_title,
                           palette = scales::alpha(ArchR::paletteDiscrete(unique(x$BP$reducedTerms$parent)), 0.3),
                           fontcolor.labels = c("#FFFFFFDD", "#00000080"),
                           bg.labels = 0,
                           border.col = "#00000080",border.lwds = 0.1,
                           vp = current.viewport(),
                           aspRatio = 1,    # Force square aspect ratio
                           fontsize.title = fontsize.title,
                           fontsize.labels = c(12, 8))
        } else if (!is.null(x$MF$reducedTerms)) {
          treemap::treemap(x$MF$reducedTerms,
                           index = c("parentTerm", "term"),
                           vSize = "score",
                           type = "index",
                           title = quadrant_title,border.lwds = 0.1,
                           palette = scales::alpha(ArchR::paletteDiscrete(unique(x$MF$reducedTerms$parent)), 0.3),
                           fontcolor.labels = c("#FFFFFFDD", "#00000080"),
                           bg.labels = 0,
                           border.col = "#00000080",
                           vp = current.viewport(),
                           aspRatio = 1,
                           fontsize.title = fontsize.title,
                           fontsize.labels = c(12, 8))
        } else if (!is.null(x$CC$reducedTerms)) {
          treemap::treemap(x$CC$reducedTerms,
                           index = c("parentTerm", "term"),
                           vSize = "score",
                           type = "index",
                           title = quadrant_title,
                           border.lwds = 0.1,
                           palette = scales::alpha(ArchR::paletteDiscrete(unique(x$CC$reducedTerms$parent)), 0.3),
                           fontcolor.labels = c("#FFFFFFDD", "#00000080"),
                           bg.labels = 0,
                           border.col = "#00000080",
                           vp = current.viewport(),
                           aspRatio = 1,
                           fontsize.title = fontsize.title,
                           fontsize.labels = c(12, 8))
        } else {
          # Empty plot with title and scaled size
          pushViewport(viewport(width = 0.9, height = 0.9))
          grid.rect(gp = gpar(fill = "grey95"))
          grid.text(quadrant_title, 
                    y = 0.9,
                    gp = gpar(fontsize = fontsize.title))
          grid.text("No significant terms",
                    y = 0.5,
                    gp = gpar(fontsize = 12))
          popViewport()
        }
      }, error = function(e) {
        # Error plot with title and scaled size
        pushViewport(viewport(width = 0.9, height = 0.9))
        grid.rect(gp = gpar(fill = "grey95"))
        grid.text(quadrant_title,
                  y = 0.9,
                  gp = gpar(fontsize = 14))
        grid.text(paste("Error:", e$message),
                  y = 0.5,
                  gp = gpar(fontsize = 12))
        popViewport()
      })
    } else {
      # Empty panel with title and scaled size
      pushViewport(viewport(width = 0.9, height = 0.9))
      grid.rect(gp = gpar(fill = "grey95"))
      grid.text(quadrant_title,
                y = 0.9,
                gp = gpar(fontsize = 14))
      grid.text("No data",
                y = 0.5,
                gp = gpar(fontsize = 12))
      popViewport()
    }
    
    popViewport()
  }
  
  # # Add main title for the entire plot
  # pushViewport(viewport(y = 0.98))
  # grid.text(paste("GO Terms Analysis -", stg),
  #           gp = gpar(fontsize = 16, fontface = "bold"))
  # popViewport()
  
  dev.off()
}


