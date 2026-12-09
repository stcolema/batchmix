library(batchmix)
f <- batchmix:::.prepareBatchInfo
# User builds batch_info in batch order 1..4 from a sorted table
meta <- data.frame(batch = c(3,1,4,2), op = c("c","a","d","b"))
bi <- meta[order(meta$batch), "op", drop = FALSE]   # rows now in batch order 1..4, rownames "2","4","1","3"
print(bi); print(.row_names_info(bi))
p <- f(bi, rep(1:4, each=2), 4)
print(p$data)
# automatic rownames set by rownames<- "1".."4"
d <- data.frame(op=c("a","b")); rownames(d) <- c("1","2"); print(.row_names_info(d))
