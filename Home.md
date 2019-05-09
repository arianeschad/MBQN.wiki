# MBQN Package

Mean/Median-balanced quantile normalization for preprocessing omics data

## Description

This package contains a modified quantile normalization (QN) for
preprocessing and analysis of omics or other matrix-like organized data
with intensity values biased by global, columnwise distortions of
intensity mean and scale. The modification balances the mean intensity
of features (rows) which are rank invariant (RI) or nearly rank
invariant (NRI) across samples (columns) before quantile normalization
\[1\]. This helps to prevent an over-correction of the intensity
profiles of RI and NRI features by classical QN and therefore supports
the reduction of systematics in downstream analyses. Additional package
functions help to detect, identify, and visualize potential RI or NRI
features in the data and demonstrate the use of the modification.

## Installation
Installation is decribed at the start page of this github repository:<br/>
<https://github.com/arianeschad/MBQN>,
<br/>

## Basic Usage

The package provides two basic functions: `mbqn()` applies quantile
normalization or mean-balanced quantile normalization to a matrix.
`mbqnNRI()` applies quantile normalization and mean balanced quantile
normalization only to selected nearly rank invariant and rank invariant
features, specified by a threshold or manually. The input matrix may
contain NAs. To run one of these functions you will need to provide an
input matrix similar to the data matrix in `mbqnDemo()`. 
The argument `FUN` is used to select between classical
quantile normalization (default), and mean or median balanced quantile
normalization. The function `mbqnCheckSaturation()` can be used to check
a data matrix for rank or nearly rank invariant features. It provides a
list of potential RI/NRI features, a rank invariance frequency, and a
graphical output.

## Examples

Example 1: Generate a distorted omics-like matrix of log2-transformed
intensities with missing values and a single rank invariant feature:

``` r
## basic example
library("MBQN")
# mtx <- matrix(c(5,2,3,NA,4,1,4,2,3,4,6,NA),ncol=3)
set.seed(1234)
mtx <- mbqnSimuData("omics.dep")
mtx <- mbqnSimuDistortion(mtx)$x.mod
```

``` r
mbqnBoxplot(mtx, irow = 1, main = "unnormalized")
```

<img src="README-figure1-1.png" title="Fig. 1 Boxplot of the unnormalized, distorted intensity data matrix. The first feature is an RI feature (red line). It has maximum intensity for each sample!" alt="Fig. 1 Boxplot of the unnormalized, distorted intensity data matrix. The first feature is an RI feature (red line). It has maximum intensity for each sample!" style="display: block; margin: auto;" />
<br /> Apply check for rank invariant (RI) or nearly rank invariant
(NRI) features to the data matrix and visualize result:

``` r
ri.obj <- mbqnGetNRIfeatures(mtx, low_thr = 0.5)
#> [1] "Maximum frequency of RI/NRI feature(s):  100 %"
```

``` r
mbqnPlotRI(ri.obj)
```

<img src="README-figure2-1.png" title="Fig. 2 Correctly detected and identified RI feature with a data coverage of 100% across samples." alt="Fig. 2 Correctly detected and identified RI feature with a data coverage of 100% across samples." style="display: block; margin: auto;" />
<br /> Apply quantile normalization with and without balancing the RI
feature and compare the intensity features:

``` r
mtx.norm <- mbqnNRI(x = mtx, FUN = median, verbose = FALSE) # mbqn
mtx.qn <- mbqnNRI(x = mtx, FUN = NULL, verbose = FALSE) # QN
mbqnBoxplot(mtx.norm, irow = ri.obj$ip, vals = data.frame(QN = mtx.qn[ri.obj$ip,]), main = "normalized")
```

<img src="README-figure3-1.png" title="Fig. 3 Quantile normalized intensities with balanced and unbalanced normalized RI feature. Classical quantile normalization suppresses any intensity variation of the RI feature, while MBQN preserves its variation while reducing systematic batch effects!" alt="Fig. 3 Quantile normalized intensities with balanced and unbalanced normalized RI feature. Classical quantile normalization suppresses any intensity variation of the RI feature, while MBQN preserves its variation while reducing systematic batch effects!" style="display: block; margin: auto;" />

<br /><br /> <br /><br /> Example 2: This example downloads an LFQ
intensity dataset from the PRIDE repository, normalizes the data,
identifies RI/NRI features, and give graphical output. One can choose
between four data sets. By default data files are stored in the current
working directory currentdir/PXDxxx.

## Example with data from the PRIDE repository

The following example illustrates normalization of LFQ intensity data from the PRIDE repository.
For illustration purpose, we use the data set "PXD001584" (file size 10.8 MB)

Other data examples are
*  "PXD005138" - contains one RI feature (file size 7440.6 MB) 
*  "PXD005861" - contains one RI feature (file size 334.7 MB) 
*  "PXD006617" - contains one RI feature (file size 290.8 MB) 

``` r
  pxd_id <- "PXD001584"   
  
  # Load file
  out <- mbqnLoadFile(pxd_id, source.path = source.path, file.pattern = "proteinGroups.txt")
  featureAnnotations <- out$featureAnnotations
  mtx <- out$mtx

  # filter for potential contaminants and identified only by site features
  mtx <- mtx[!out$ixs,]
  featureAnnotations <- featureAnnotations[!out$ixs,]

  low_thr <- 0.5
  ylim <- NULL
  ix <- seq_len(ncol(mtx))

  ix <- c(1:9,19:27)
  mtx <- mtx[,ix]
  ylim.qn <- ylim <- c(22.5,36)

  ####################################################################################
  res <- mbqnPlotAll(mtx,
                     FUN = median,
                     low_thr = low_thr,
                     las = 2,
                     type = "l",
                     feature_index = NULL,
                     show_nri_only = TRUE,
                     axis.cex = 0.5,
                     y.intersp= 0.5)
  dev.off()

  # get protein name of strongest nri/ri feature
  nri_max <- as.numeric(names(which.max(res$nri)))
  #featureAnnotations$proteinDescription[nri_max]
  #featureAnnotations$proteinName[nri_max]
  #featureAnnotations$nbPeptides[nri_max]

  df <- lapply(seq_len(ncol(featureAnnotations)),function(j) featureAnnotations[[j]][[nri_max]])
  names(df)<- names(featureAnnotations)

  # truncate long name strings
  df$proteinName <-  paste(strtrim(df$proteinName,80),"...")
  df$proteinDescription <- paste(strtrim(df$proteinDescription,80),"...")

  colnames(mtx) <- gsub("LFQ intensity","",colnames(mtx))
  mbqn.mtx <- mbqn(mtx,FUN = median)
  qn.mtx <- mbqn(mtx,FUN = NULL)

  # Boxplot of QN intensity features, highlight RI/NRI Features
  if(length(ylim)==0) {
    ylim <- c(floor(min(range(mbqn.mtx, na.rm = TRUE))),ceiling(max(range(mbqn.mtx, na.rm = TRUE))))
    ylim.qn <- c(floor(min(range(qn.mtx, na.rm = TRUE))),ceiling(max(range(mbqn.mtx, na.rm = TRUE))))
  }
  #colnames(qn.mtx) <- colnames(mbqn.mtx) <- ix

  plot.new()
  frame()
  mbqnBoxplot(mtx = qn.mtx,main = paste("QN"),
              ylab = "LFQ intensity",
              ylim = ylim, xlab = "",las =2,
              irow = c(as.numeric(names(res$nri))), y.intersp = 0.5)

  plot.new()
  frame()
  
  # select a qn feature:
  is.full.feature <- which((apply(is.na(mtx),1,sum))==0)[1]
  df <- data.frame(QN.feature = qn.mtx[is.full.feature,])
  names(df) <- paste("QN feature", is.full.feature)
  mbqnBoxplot(mtx = mbqn.mtx,main = "MBQN with QN-feature",
              irow = c(as.numeric(names(res$nri)),is.full.feature),
              xlab= "", las =2,
              ylab = "LFQ intensity",
              vals = df,
              ylim = ylim, y.intersp = 0.5)
  
  # QN of data and balance only NRI/RI features
  dev.off()
  plot.new()
  frame()
  par(mfrow = c(1,1))

  df <- data.frame(qn.mtx[as.numeric(names(res$nri)),])
  if(ncol(df)==1) df <- t(df)
  rownames(df) <- paste("QN feature",names(res$nri))
  df2 <- data.frame(mtx[as.numeric(names(res$nri)),])
  if(ncol(df2)==1) df2 <- t(df2)
  rownames(df2) <- paste("unnormal. feature",names(res$nri))
  colnames(df) <- colnames(df2)
  df <- rbind(df,df2)
  df <- as.data.frame(t(df))

  mtx.nri <- mbqnNRI(mtx,FUN = median,low_thr = 0.5, verbose = FALSE)
  mbqnBoxplot(mtx = mtx.nri,
              irow = as.numeric(names(res$nri)),
              ylim = ylim.qn, xlab= "", las=2,
              ylab = "LFQ intensity",
              vals = df,lwd = 1.,
              main = "QN with RI/NRI balanced",
              cex.axis = 1, cex.lab = .9, cex = .9, y.intersp = 0.5)
```

In order to run `mbqnExample()`, the respective proteinGroups.txt file
must be first downloaded from PRIDE, e.g. with `MBQN:::get_pxdfile()` to
a user-specified directory or you can directly download the data by
running `mbqnExample()` to currentdir/PXDxxx.

## Figures

Figures created with MBQN are saved as pdf in the current working
directory.

## Documentation

To view the documentation for MBQN, type in R:

``` r
??MBQN
```

## Example workflow


## References

\[1\] A. Schad and C. Kreutz, MBQN: an R/Bioconductor package for mean/
median-balanced quantile normalization. In prep. 2019 <br/> \[2\]
Ritchie, M.E., Phipson, B., Wu, D., Hu, Y., Law, C.W., Shi, W., and
Smyth, G.K. (2015). limma powers differential expression analyses for
RNA-sequencing and microarray studies. Nucleic Acids Research 43(7),
e47. <br/> \[3\] Ben Bolstad (2018). preprocessCore: A collection of
pre-processing functions. R package version 1.44.0.
<https://github.com/bmbolstad/preprocessCore>. <br/> \[4\] Laurent Gatto
(2019). rpx: R Interface to the ProteomeXchange Repository. R package
version 1.18.1. <https://github.com/lgatto/rpx>.
