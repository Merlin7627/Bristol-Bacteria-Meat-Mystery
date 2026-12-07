dir.create("results", showWarnings = FALSE)
library("ape")

outlet_alignment <- read.dna(
  "inputs/dna_alignment.fasta",
  format = "fasta"
)
outlet_alignment

raw_distances <- dist.dna(
  outlet_alignment,
  model = "raw"
)

as.matrix(raw_distances)[1:3, 1:3]

jc_dist <- ape::dist.dna(
  outlet_alignment,
  model = "JC69"
)

pcoa_result <- cmdscale(
  jc_dist,
  k = 10,
  eig = TRUE
)

library(ggplot2)

# Extract PCoA coordinates
pcoa_df <- as.data.frame(pcoa_result$points)

# Name the first ten coordinate axes
colnames(pcoa_df) <- paste0("PCoA", seq_len(ncol(pcoa_df)))

# Calculate percentages from positive eigenvalues
eig <- pcoa_result$eig
variance <- 100 * eig / sum(eig[eig > 0])

pcoa_df$Outlet <- sub("_seq.*$", "", rownames(pcoa_df))
table(pcoa_df$Outlet)

# Plot PCoA1 against PCoA2
p1 <- ggplot(pcoa_df, aes(x = PCoA1, y = PCoA2, colour = Outlet)) +
  geom_point(size = 3, alpha = 0.8) +
  labs(
    x = paste0("PCoA1 (", round(variance[1], 1), "%)"),
    y = paste0("PCoA2 (", round(variance[2], 1), "%)"),
    title = "PCoA of DNA sequences by food outlet"
  ) +
  theme_classic()

p1

# Extract all 10 PCoA axes for clustering
pcoa_coords <- pcoa_df[, paste0("PCoA", 1:10)]

# Perform k-means clustering
km <- kmeans(
  pcoa_coords,
  centers = 3,
  nstart = 25
)

# Store the cluster assignments
pcoa_df$Cluster <- factor(km$cluster)

library(cluster)

# Calculate Euclidean distances in the PCoA space
pcoa_dist <- dist(pcoa_coords)

# Test different numbers of clusters
k_values <- 2:10
mean_silhouette <- numeric(length(k_values))

set.seed(123)
for (i in seq_along(k_values)) {
  km_test <- kmeans(
    pcoa_coords,
    centers = k_values[i],
    nstart = 25
  )
  
  sil <- silhouette(km_test$cluster, pcoa_dist)
  mean_silhouette[i] <- mean(sil[, "sil_width"])
}

pdf("results/silhouette.pdf")
plot(
  k_values,
  mean_silhouette,
  type = "b",
  pch = 19,
  xlab = "Number of clusters (k)",
  ylab = "Mean silhouette width",
  main = "Choosing the Number of Clusters"
)

dev.off()

optimal_k <- k_values[which.max(mean_silhouette)]

optimal_k
max(mean_silhouette)

# Rerun k-means using the optimal number of clusters
set.seed(123)
km_optimal <- kmeans(
  pcoa_coords,
  centers = optimal_k,
  nstart = 25
)

# Store cluster assignments
pcoa_df$Clusters <- factor(km_optimal$cluster)

p2 <- ggplot(pcoa_df, aes(x = PCoA1, y = PCoA2, colour = Clusters)) +
  geom_point(size = 3, alpha = 0.9) +
  labs(
    x = paste0("PCoA1 (", round(variance[1], 1), "%)"),
    y = paste0("PCoA2 (", round(variance[2], 1), "%)"),
    title = "K-means clustering of bacterial DNA sequences",
    colour = "Cluster"
  ) +
  theme_classic()

table(pcoa_df$Outlet, pcoa_df$Clusters)

# Convert JC69 distances to a matrix
jc_matrix <- as.matrix(jc_dist)

# Select one representative sequence per cluster
representative_ids <- character(optimal_k)

for (i in seq_len(optimal_k)) {
  group_ids <- sort(rownames(pcoa_df)[pcoa_df$Clusters == i])
  group_distances <- jc_matrix[group_ids, group_ids]
  mean_distances <- rowSums(group_distances) / (length(group_ids) - 1)
  
  representative_ids[i] <- group_ids[which.min(mean_distances)]
}

data.frame(
  Cluster = seq_len(optimal_k),
  Representative = representative_ids
)

# Extract the five representative DNA sequences
combined <- readLines("all_sequences.fasta")
sequences <- combined[seq(2, length(combined), 2)]
names(sequences) <- sub("^>", "", combined[seq(1, length(combined), 2)])
stopifnot(all(representative_ids %in% names(sequences)))
representative_sequences <- sequences[representative_ids]

# Check sequence IDs and lengths
nchar(representative_sequences)

# Write representative sequences to a FASTA file
records <- paste0(">", representative_ids, "\n", representative_sequences)

writeLines(
  records,
  "representative_sequences.fasta"
)
ggsave("results/pcoa_outlets.png", p1, width = 9, height = 6, dpi = 300)
ggsave("results/pcoa_clusters.png", p2, width = 9, height = 6, dpi = 300)
write.csv(as.data.frame.matrix(table(pcoa_df$Outlet, pcoa_df$Clusters)),
          "results/outlet_counts.csv")
write.csv(data.frame(k = k_values, silhouette = mean_silhouette),
          "results/silhouette.csv", row.names = FALSE)
write.csv(data.frame(Cluster = seq_len(optimal_k), Representative = representative_ids),
          "results/representatives.csv", row.names = FALSE)
write.csv(pcoa_df, "results/pcoa_coordinates.csv")
