# Contact networks and lab-worker placement.

# Barabasi-Albert preferential-attachment network.
# Same algorithm and random-number calls as the original BarabasiAlbert()
# (Paper3_Main_script_*.R); returns a plain N x N 0/1 matrix (no class).
# rowSums() replaces apply(CM, 1, sum): identical values (exact integer sums), faster.
# Nodes are added one at a time: node i links to up to K existing nodes, chosen with probability
# proportional to their current number of contacts ("the rich get richer"). Early nodes have the
# longest time to gather links, so nodes 1-20 are among the most connected ("hub" placement).
ba_network <- function(N, K) {
  CM <- matrix(0, ncol = N, nrow = N)
  CM[1, 2] <- 1                     # start from two connected nodes
  CM[2, 1] <- 1
  for (i in 3:N) {
    probs <- rowSums(CM)            # current number of contacts of each node
    # min(K, i - 1) distinct existing nodes (sample() draws without replacement; nodes not yet
    # added have probability 0), so node i gets K links, or fewer for the first few nodes
    link <- unique(sample(c(1:N)[-i], size = min(c(K, i - 1)), prob = probs[-i]))
    CM[i, link] <- CM[link, i] <- 1 # contacts are symmetric
  }
  CM
}

# The fixed set of networks used by every scenario: network k <- set.seed(seeds[k]).
# 10 networks of 1,000 people, each new node making up to 4 links (Methods, "Population and
# contact network").
build_networks <- function(seeds = 1001:1010, N = 1000L, K = 4L) {
  lapply(seeds, function(s) { set.seed(s); ba_network(N, K) })
}

# Random lab-worker placement: n_lw distinct nodes, using the current RNG state.
sample_lw <- function(N, n_lw = 20L) sample(N, n_lw)
