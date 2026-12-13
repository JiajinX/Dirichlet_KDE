invisible(lapply(dir("R", full.names = TRUE), source))

pdf("figures/7-simumix_uni.pdf", width = 5, height = 5)
no <- 1:6
for (i in no) betaplot(Dir_mix(i, 2))
for (i in no) betaplot(Norm_mix(i, 1))
dev.off()

pdf("figures/7-simumix.pdf", width = 5, height = 5)
no <- 1:6
for (i in no) plot(Dir_mix(i))
for (i in no) plot(Norm_mix(i))
dev.off()

