#08-03-2023-Concatenate Megadb-DN

#Today I wrote code to try to concatenate 723 files from the 
#AmitLab dataset (https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE195452)
#to create a mega dataframe (megadf) in order to do a first-step global clustering 
#approach with the Seurat pipeline. There are 2 more files that I excluded from 
#this megadf which are the ATAC-seq files for patients and healthy (GSM5884740 and
#GSM5884742, respectively). 


#In order to retain the information on which patient the data comes from, I
#appended the filename (which contains this information) as a prefix to each
#column name (lines 32-51)

library(tidyverse)
library(dplyr)
library(Seurat)
library(tools)
library(data.table)

#setwd("~/palmer_scratch/")
setwd("/Users/dan/Documents/R projects/Test LGR5 2 files/Files")
getwd()

##create list of files in directory
filenames <- list.files(path="~/palmer_scratch/Amit_cm/", pattern="*.txt", full.names=TRUE, recursive=FALSE)
View(as.data.frame(colnames(df)))
#read in list items as tables
ldf <- lapply(filenames, read.table)

#bind each df in the list by column
df <- do.call(cbind, ldf) %>%
  as.data.table(keep.rownames = TRUE)

#create filename subsetting list
namelist <- sub('\\..*$', '', basename(filenames))
namelistexp <- matrix(nrow = 1, ncol = length(namelist))
namelistexp[] <- namelist
count = 384

#expand df
expTEST <- transform(namelistexp[rep(seq_len(ncol(namelistexp)), each = count)], 
                     Replicate = 1:count, row.names = NULL) %>%
  as.data.frame()

#extract names from dataframe
cnames <- expTEST[,1] %>%
  as.data.frame()

#shift cnames by 1 to account for id column ("rn") in df
cnames <- rbind("", cnames)

#append GSM/AB prefix to each column (well)
colnames(df) <- paste(cnames[,1], colnames(df), sep = "_")

#save df
fwrite(df, "/vast/palmer/scratch/hinchcliff/dan46/megadf.csv")
