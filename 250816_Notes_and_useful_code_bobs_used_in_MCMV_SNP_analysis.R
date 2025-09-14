#Script to identify SNPs present that characterise groups of sequences in an
#alignment. Need spreadsheet listing sequence names as groups, alignment file
library(seqinr)
subset_SNPs <- function(align, grps, ){
  aln <- read.alignment(align, "fasta")
}
#Convert alignment object to matrix
alnmat <- as.matrix.alignment(aln)


#Get ambiguity codes:
amb()[5:16]



#Polymorphic sites
length(unique(site))>1

#To get the rows with certain names
which((test %in% c("MCMV_T1F7S2_T1F7S2\r", "MCMV_T2F5S1_T2F5S1\r"))
      
#Need factor vector to pass as argument to group finding script
loc <- read.csv("220816_Sequence_locations_for_welch.csv")
loc$Region # gives factor vector

#Getting sample of rand values when clusters are randomised
rand_mat <- matrix(0,4441,100)
for (i in 1:length(rand_mat[1,])){
  classes <- sample(classes) #randomise location factor vector
  rand_mat[,i] <- apply(amb2mat,MARGIN=2,group_finder,group=classes) #fill matrix with adj.rand.values
}
#Trim matrix to sections used in phylogeny
rand_mat_trim <- rand_mat[83:4342,]
#convert to vector and combine with real rand scores
rand_vec <- as.vector(rand_mat_trim)
amb2_rand_trim <- amb2_rand[83:4342]
rand_vec_trim <- c(amb2_rand_trim, rand_vec)
cluster <- c(rep("Phylo",4260),rep("Random",426000))


#Plotting distribution of my and random groups
rand_vec <- as.vector(rand_mat)
#Now make long data frame
rand_vec <- c(m,rand_vec)
names_vec <- c(rep("Phylo",4702),rep("Random",470200))
g_rand <- cbind(names_vec, rand_vec)
colnames(g_rand) <- c("Clustering", "rand")
g_rand_data <- data.frame(g_rand)
#ggplot
p <- ggplot(g_rand_data, aes(x=Clustering, y=rand))
p <- p + geom_boxplot() + xlab("Cluster selection") + ylab("Adj rand Index") + ggtitle("250816 Trimmed rand Index against Clustering Method, no zeros, amb2 MCMV")

#remove ambig sites from matrix
amb10mat_noambig <- amb10mat[,which(amb10_ambig_sites != True)]

#to get matrix of alignment in which rand score is positive
pos_rand_mat <- rand_storer(amb2mat, group=amb2_correct_locations)
pos_rand_mat_con <- pos_rand_mat[,which(pos_rand_mat[1,] !=0)]
colnames(pos_rand_mat_con) <- which(pos_rand_mat[1,] !=0)
rownames(pos_rand_mat_con) <- rownames(amb2mat)
write.csv(pos_rand_mat_con, "260816_pos_randscore_alignment_amb10.csv")

#plots of SNP density across MCMV genome NOW SEE R FUNCTION FOR THIS
amb10_polysites = apply(amb10mat, MARGIN=2, poly_finder)
amb10_polysite_vec = rep(0,4702)
x <- names(which(amb10_polysites == T))
x = as.numeric(x)
amb10_polysite_vec[x] = 1
window_size = 100
step_size = 20
amb10_polysite_vecsmooth <- slidemean(amb10_polysite_vec, window_size, step_size)
pos <- seq(1,length(amb10_polysite_vec), step_size)
dat_amb10_poly = cbind(pos, amb10_polysite_vecsmooth)
dat_amb10_poly = data.frame(dat_amb10_poly)
p <- ggplot(dat_amb10_poly, aes(x=pos, y=amb10_polysite_vecsmooth))
p <- p + geom_line()
p

#could also do boxplot of partitions used in Bayesian
