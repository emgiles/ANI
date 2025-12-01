### Make heatmap of ANI results ####
# Load required libraries
library(ggplot2)
library(reshape2)
library(dplyr)
library(stringr)
library(phytools)
library(ape)
library(ggtree)

setwd("/full_path/ANI_results")


##### Read in table to change labels ######
tip_info <- read.delim("/full_path_phylogeny_info/tip_info.txt" , header = TRUE)
head(tip_info)

tip_info <- tip_info %>% select(-X)

tip_info <- tip_info %>%
  mutate(tag1 = paste(Species, Strainname, sep = "_"))

# Capitalize genus letter
tip_info$tag1 <- str_to_title(tip_info$tag1)  # Capitalizes the first letter of each word

# Add zeros to accession
tip_info$GenBank <- str_pad(tip_info$GenBank, width = 9, side = "left", pad = "0")
head(tip_info)



##### Read in dendrogram ####
dendrogram1 <- read.tree("dendrogram/species_tree_dendrogram.tre")
dendrogram2 <- read.tree("dendrogram/SpeciesTree_rooted.txt")
plot.multiPhylo(dendrogram1)

class(dendrogram2)
dendrogram2$tip.label

##### Read the matrix file #####
matrix_data <- read.csv("matrix_output_19mar25.txt", header = TRUE, row.names = 1)
head(matrix_data)
str(matrix_data)
matrix_data <- as.matrix(matrix_data)

new_order <- c("CCCM136", "CCCM144", "CCCM153", "X964036635", 
                     "X041283725", "X041283685", "CCCM150", "X022381255", 
                     "X900239185", "X021206045", "CCCM006", "CCCM102", "CCCM133", 
                     "X004803875", "X900119795", "X045591375", "CCCM023", "CCCM029",
                     "CCCM032", "X001693415", "X030549005", "X964513085")


new_order2 <- c("CCCM133","CCCM102","CCCM006","X900119795","X004803875",
               "X045591375","CCCM032","CCCM029","CCCM023","X001693415",
               "X030549005","X964513085","CCCM153","CCCM144","CCCM136",
               "X964036635", "X041283725", "X041283685", "X900239185",
               "CCCM150", "X022381255", "X021206045")

# Reorder matrix columns
matrix_data <- matrix_data[, new_order2]

# Set self self comparisons to 1
matrix_data[matrix_data == 0] <- 1

# write table
getwd()
write.table(matrix_data, file = "ANI_table_cleaned_5aug2025.txt", sep = "\t", quote = FALSE, row.names = FALSE)

# Ensure matrix rownames match tree tip labels
rownames(matrix_data) <- as.character(rownames(matrix_data))
colnames(matrix_data) <- as.character(colnames(matrix_data))

setdiff(rownames(matrix_data), dendrogram2$tip.label)  # Should return character(0) if they match

phylo.heatmap(dendrogram2, matrix_data)

colors<-colorRampPalette(colors=c("blue","red"))(1000)
phylo.heatmap(dendrogram2, matrix_data, colors=colors)

# increase margin area
par(mar = c(1, 0, 0, 1))  # Increase top margin

dev.off()

# Set zlim to restrict colors between 0.7 and 1
phylo.heatmap(dendrogram2, matrix_data, colors = colors, cex.axis = 0.7, cex= .2, treeheight= 5)

ggsave("ANI_heatmap_19mar25.pdf", plot = p, width = 10, height = 15, dpi = 300)
getwd()



dendrogram2$tip.label
rownames(matrix_data)
head(matrix_data)

####FIX LABELS####
# Update the tip label in the dendrogram
dendrogram2$tip.label[dendrogram2$tip.label == "900119795"] <- "NCIMB2154"
dendrogram2$tip.label[dendrogram2$tip.label == "004803875"] <- "TM-KORJJ"
dendrogram2$tip.label[dendrogram2$tip.label == "045591375"] <- "TCFB0813"
dendrogram2$tip.label[dendrogram2$tip.label == "001693415"] <- "UCD-KL19"
dendrogram2$tip.label[dendrogram2$tip.label == "030549005"] <- "A2R05"
dendrogram2$tip.label[dendrogram2$tip.label == "964513085"] <- "strain unknown"
dendrogram2$tip.label[dendrogram2$tip.label == "964036635"] <- "TD3509T"
dendrogram2$tip.label[dendrogram2$tip.label == "041283725"] <- "C3U5"
dendrogram2$tip.label[dendrogram2$tip.label == "041283685"] <- "AM10B"
dendrogram2$tip.label[dendrogram2$tip.label == "900239185"] <- "TNO006"
dendrogram2$tip.label[dendrogram2$tip.label == "022381255"] <- "NVIB-2471"
dendrogram2$tip.label[dendrogram2$tip.label == "021206045"] <- "NVIB-1058"
#dendrogram2$tip.label[dendrogram2$tip.label == ""] <- ""

# Update the corresponding row name in matrix_data
rownames(matrix_data)[rownames(matrix_data) == "900119795"] <- "NCIMB2154"
rownames(matrix_data)[rownames(matrix_data) == "004803875"] <- "TM-KORJJ"
rownames(matrix_data)[rownames(matrix_data) == "045591375"] <- "TCFB0813"
rownames(matrix_data)[rownames(matrix_data) == "001693415"] <- "UCD-KL19"
rownames(matrix_data)[rownames(matrix_data) == "030549005"] <- "A2R05"
rownames(matrix_data)[rownames(matrix_data) == "964513085"] <- "strain unknown"
rownames(matrix_data)[rownames(matrix_data) == "964036635"] <- "TD3509T"
rownames(matrix_data)[rownames(matrix_data) == "041283725"] <- "C3U5"
rownames(matrix_data)[rownames(matrix_data) == "041283685"] <- "AM10B"
rownames(matrix_data)[rownames(matrix_data) == "900239185"] <- "TNO006"
rownames(matrix_data)[rownames(matrix_data) == "022381255"] <- "NVIB-2471"
rownames(matrix_data)[rownames(matrix_data) == "021206045"] <- "NVIB-1058"

# Update the corresponding column name in matrix_data
colnames(matrix_data)[colnames(matrix_data) == "X900119795"] <- "NCIMB2154"
colnames(matrix_data)[colnames(matrix_data) == "X004803875"] <- "TM-KORJJ"
colnames(matrix_data)[colnames(matrix_data) == "X045591375"] <- "TCFB0813"
colnames(matrix_data)[colnames(matrix_data) == "X001693415"] <- "UCD-KL19"
colnames(matrix_data)[colnames(matrix_data) == "X030549005"] <- "A2R05"
colnames(matrix_data)[colnames(matrix_data) == "X964513085"] <- "strain unknown"
colnames(matrix_data)[colnames(matrix_data) == "X964036635"] <- "TD3509T"
colnames(matrix_data)[colnames(matrix_data) == "X041283725"] <- "C3U5"
colnames(matrix_data)[colnames(matrix_data) == "X041283685"] <- "AM10B"
colnames(matrix_data)[colnames(matrix_data) == "X900239185"] <- "TNO006"
colnames(matrix_data)[colnames(matrix_data) == "X022381255"] <- "NVIB-2471"
colnames(matrix_data)[colnames(matrix_data) == "X021206045"] <- "NVIB-1058"


# Check if the tip labels match the row names
all(rownames(matrix_data) %in% dendrogram2$tip.label)  # Should return TRUE

# Plot the heatmap
phylo.heatmap(dendrogram2, matrix_data, colors = colors, cex.axis = 0.6, cex.main = 0.8, cex.lab = 0.8)




# Example coordinates, adjust them based on your specific node and desired rectangle position
# Add a rectangle with clear fill and purple border
rect(xleft = 0.6, ybottom = .0005, xright = 3, ytop = 0.4, 
     col = NA,               # Clear fill
     border = "purple",      # Purple border
     lwd = 3) 





#### BASIC HEATMAP ####
# Add row names as a column to the data frame
#matrix_data$Row <- as.character(rownames(matrix_data))
#head(matrix_data)

# Reshape the data to a long format using melt()
long_data <- melt(matrix_data, id.vars = "Row", variable.name = "Column", value.name = "value")
head(long_data)
summary(long_data$value)

# Reorder columns and rows
ordered_columns <- c("CCCM136", "CCCM144", "CCCM153", "X964036635", 
                     "X041283725", "X041283685", "CCCM150", "X022381255", 
                     "X900239185", "X021206045", "CCCM006", "CCCM102", "CCCM133", 
                     "X004803875", "X900119795", "X045591375", "CCCM023", "CCCM029",
                     "CCCM032", "X001693415", "X030549005", "X964513085")
ordered_rows <- c("CCCM136", "CCCM144", "CCCM153", "964036635", 
                  "041283725", "041283685", "CCCM150", "022381255", 
                  "900239185", "021206045", "CCCM006", "CCCM102", "CCCM133", 
                  "004803875", "900119795", "045591375", "CCCM023", "CCCM029",
                  "CCCM032", "001693415", "030549005", "964513085")

# Reorder the 'Column' and 'Row' factors based on the specified order
long_data$Column2 <- factor(long_data$Column, levels = ordered_columns)
long_data$Row2 <- factor(long_data$Row, levels = ordered_rows)
head(long_data)

# Heatmap with logarithmic scale and adjusted midpoint
heatmap_plot <- ggplot(long_data, aes(x = Column2, y = Row2, fill = value)) +
  geom_tile() +
  scale_fill_gradient2(low = "blue", high = "red", mid="white",
                       midpoint = .85, # Adjust midpoint dynamically
                       limits = c(0.7, 1), # Adjust limits dynamically
                       name = "ANI") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), 
        axis.text.y = element_text(size = 8)) +
  labs(title = "", x = "", y = "")

# Display the heatmap
print(heatmap_plot)



#####SCRATCHBOOK#######
