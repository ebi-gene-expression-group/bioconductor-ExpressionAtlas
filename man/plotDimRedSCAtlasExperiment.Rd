\name{ plotDimRedSCAtlasExperiment }
\alias{ plotDimRedSCAtlasExperiment }
\title{ Plot Dimensionality reductions of a Single-Cell Expression Atlas experiment }
\description{
    This function plots dimensionality reduction (PCA, t-sne, UMAP) of 
    a SingleCellExperiment object representing a Single-Cell Expression Atlas experiment.
}
\usage{
    plotDimRedSCAtlasExperiment( sceObject, dimRed, colorby, filename = 'sc-dimred', save_pdf = FALSE, plot_layers = NULL)
}

\arguments{
    \item{ sceObject }{ Single-cell experiment object, representing a Single-Cell Expression Atlas experiment, obtained with the function \code{getAtlasSCExperiment}. }
    \item{ dimRed }{ Dimensionality reduction to plot. Options are: "X_pca", "X_tsne_perplexity_10", "X_umap_neighbors_20", etc. }
    \item{ colorby }{ Column name in \code{colData} to color the cells by. }
    \item{ filename }{
         File name or path for the heatmap PDF. Defaults to
        \code{"sc-dimred"}, which is saved as \code{sc-dimred.pdf}.
    }
    \item{ save_pdf  }{
        Save PDF file with the heatmap. Default is \code{FALSE}.
    }
    \item{ plot_layers }{
        Allows user to put a list of ggplot2 components, such as themes, to be added before saving and returning the dot plot. 
        For example, \code{list(theme_classic())}.
        Defaults to \code{NULL}, which adds no additional components.
    }
}

\value{
    A ggplot2 geom point visualisation, which can be further customised by the user.

}

\examples{
    # Example of plotting PCA dimensionality reduction colored by age

    # Download the experiment summary for E-ENAD-19
    enad19 <- getAtlasSCExperiment( "E-ENAD-19" )

    plotDimRedSCAtlasExperiment(enad19, dimRed = "X_pca", colorby = "age", save_pdf = FALSE, plot_layers = NULL)
}
