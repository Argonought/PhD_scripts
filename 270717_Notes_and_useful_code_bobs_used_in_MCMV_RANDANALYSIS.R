#Load up environment
setwd("~/Documents/PhD/Experiments/MCMV_phylogeny_construction/307/MCMV_seqs_with_amb/Nov2016_with_Hawaii_and_Ecu/Dec2016_Rand_analysis")
load("~/Documents/Computing/R/Workspaces/170116_Dec16_Randscores.RData")
source('~/Documents/Computing/R/R_scripts/Phylogeny/Rand_sampler.R')
source('~/Documents/Computing/R/R_scripts/Phylogeny/Rand_mat_maker.R')
source('~/Documents/Computing/R/R_scripts/Phylogeny/poly_storer.R')
library(seqinr)
library(ggplot2)

#Load alignment, using poly storer so only polymorphic sites are present
alnmat <- poly_storer("MUSCLEMCMV_amb10_plusNCBI_HI_andECU_full_151116_HARDTRIM.fasta", "POLYSITES")
#subset to remove KBJ sequences
alnmat = alnmat[rownames(alnmat) %in% r,]
#reorder rows to match vectors for geographic clades
alnmat = alnmat[match(r, rownames(alnmat)),]
#subset alignment so only polymorphic sites are present



#Use Rand sampler to get Rand values for randomised clades
t = rand_sampler(alnmat, 1000, groups = cluster_for_dec2016_randscores)

#Use Rand mat maker to get actual Rand values
m = rand_mat_maker(alnmat, groups=cluster_for_dec2016_randscores)

#Plotting distribution of my and random groups
#t is the output matrix of Rand sampler
rand_vec <- as.vector(t)
#Finding top 5% of ARI values
n <- 5
rand_vec <- as.vector(t)
highest = rand_vec[rand_vec > quantile(rand_vec,prob=1-n/100)]
thresh=sort(highest)[1]
#Now make long data frame
names_vec <- c(rep("Phylo",length(m)),rep("Random",length(rand_vec)))
rand_vec <- c(m,rand_vec)
g_rand <- cbind(names_vec, rand_vec)
colnames(g_rand) <- c("Clustering", "rand")
g_rand_data <- data.frame(g_rand)
g_rand_data$rand = as.numeric(g_rand_data$rand)
g_rand_data$rand = rand_vec
#ggplot
p <- ggplot(g_rand_data, aes(x=Clustering, y=rand, color=Clustering))
p <- p + geom_boxplot() + xlab("Cluster selection") + 
  ylab("ARI") + theme_bw(base_size=18) + 
  geom_hline(yintercept = thresh, linetype="longdash") +
  annotate("text", x="Phylo", y=0.18, label = "95%") +
  theme(legend.position="none")
p

