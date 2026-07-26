#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(torch))

quasar <- list.files(
  "/mnt/ceph-hdd/cold/nhr_ni_starter_26854/bulk_deconvolution/code/quasar_method/quasar_workflow/R",
  full.names = TRUE
)
invisible(lapply(quasar, source))

G <- 15000L   # set to ncol(processed$test_x) from your run
K <- 10L      # set to length(processed$celltypes)
B <- 16L
N <- 20L      # timed steps
dev <- "cuda"

sync <- function() if (cuda_is_available()) cuda_synchronize()
secs <- function(a, b) as.numeric(difftime(b, a, units = "secs"))

## ---- environment checks -------------------------------------------------
x_r <- matrix(runif(B * G), nrow = B, ncol = G)
x_t <- torch_tensor(x_r, device = dev)
cat("input dtype      :", as.character(x_t$dtype), "\n")
cat("elements/member  :", format(G * 512L, big.mark = ","), "\n")
try(cat("tf32 matmul      :",
        torch_get_float32_matmul_precision(), "\n"), silent = TRUE)

## ---- build ensemble -----------------------------------------------------
model <- tape_create_model(G, K)
model$encoder <- model$encoder$to(device = dev)
model$decoder <- model$decoder$to(device = dev)

p  <- tape_batchify(model, B)
EW <- p$EW; EB <- p$EB; DW <- p$DW
cat("EW[[1]] dtype    :", as.character(EW[[1]]$dtype), "\n")
cat("EW[[1]] shape    :", paste(EW[[1]]$shape, collapse = " x "), "\n\n")

data  <- x_t$unsqueeze(2)
masks <- lapply(tape_make_masks(c(G, 512L, 256L, 128L), 1L, dev),
                function(m) m$unsqueeze(1))

ori_sigm <- with_no_grad(tape_batched_sigmatrix(DW)$clone())
ori_pred <- with_no_grad(
  tape_batched_refract(tape_batched_encode(data, EW, EB, NULL))$clone()
)

optD <- optim_adam(DW, lr = 1e-4)
optE <- optim_adam(c(EW, EB), lr = 1e-4)

pmm <- function(z) z$abs()$mean(dim = 3L)$mean(dim = 2L)

## ---- decoder phase ------------------------------------------------------
z_fixed <- with_no_grad(tape_batched_encode(data, EW, EB, masks))

for (i in 1:3) {                                   # warmup
  optD$zero_grad()
  s <- tape_batched_sigmatrix(DW)
  l <- (pmm(torch_bmm(z_fixed, s) - data) + pmm(s - ori_sigm))$sum()
  l$backward(); optD$step()
}
sync()

tf <- tb <- to <- 0
for (i in seq_len(N)) {
  optD$zero_grad(); sync()
  a <- Sys.time()
  s <- tape_batched_sigmatrix(DW)
  l <- (pmm(torch_bmm(z_fixed, s) - data) + pmm(s - ori_sigm))$sum()
  sync(); b <- Sys.time()
  l$backward()
  sync(); c <- Sys.time()
  optD$step()
  sync(); d <- Sys.time()
  tf <- tf + secs(a, b); tb <- tb + secs(b, c); to <- to + secs(c, d)
}
cat(sprintf("DECODER  fwd %6.2f ms | bwd %6.2f ms | adam %6.2f ms | tot %6.2f ms\n",
            1000*tf/N, 1000*tb/N, 1000*to/N, 1000*(tf+tb+to)/N))

## ---- encoder phase ------------------------------------------------------
sigm_fixed <- with_no_grad(tape_batched_sigmatrix(DW))

for (i in 1:3) {
  optE$zero_grad()
  z <- tape_batched_encode(data, EW, EB, masks)
  l <- (pmm(ori_pred - z) + pmm(torch_bmm(z, sigm_fixed) - data))$sum()
  l$backward(); optE$step()
}
sync()

tf <- tb <- to <- 0
for (i in seq_len(N)) {
  optE$zero_grad(); sync()
  a <- Sys.time()
  z <- tape_batched_encode(data, EW, EB, masks)
  l <- (pmm(ori_pred - z) + pmm(torch_bmm(z, sigm_fixed) - data))$sum()
  sync(); b <- Sys.time()
  l$backward()
  sync(); c <- Sys.time()
  optE$step()
  sync(); d <- Sys.time()
  tf <- tf + secs(a, b); tb <- tb + secs(b, c); to <- to + secs(c, d)
}
cat(sprintf("ENCODER  fwd %6.2f ms | bwd %6.2f ms | adam %6.2f ms | tot %6.2f ms\n",
            1000*tf/N, 1000*tb/N, 1000*to/N, 1000*(tf+tb+to)/N))


p1 <- torch_randn(c(4, 100, 50), device = "cuda", requires_grad = TRUE)
p2 <- p1$detach()$clone()$requires_grad_(TRUE)
o1 <- optim_adam(list(p1), lr = 1e-4)
o2 <- tape_fused_adam(list(p2), lr = 1e-4)
for (i in 1:50) {
  o1$zero_grad(); (p1^2)$sum()$backward(); o1$step()
  o2$zero_grad(); (p2^2)$sum()$backward(); o2$step()
}
print(as.numeric((p1 - p2)$abs()$max()))