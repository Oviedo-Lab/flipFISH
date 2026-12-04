# File written by Claude Fable 5.2

# Tests for the error-correction rule and for the default maxHam.
#
# The rule (build_correction_table() in src/main.cpp): a read is corrected to the nearest barcode
# within maxHam bit flips of it, provided exactly one barcode is nearest. A read within maxHam of
# no barcode, or with two or more barcodes tied for nearest, is undecodable.
#
# The default (check_data() in R/main.R): maxHam = floor((d_min - 1)/2), for d_min the minimum
# Hamming distance between codebook entries, which is the largest value at which no read can be
# within maxHam of two barcodes.

library(flipFISH)

# Three barcodes, eight bits. A and C, and B and C, are 4 flips apart; A and B are 8 apart.
codebook <- rbind(
  GeneA     = c(1, 1, 1, 1, 0, 0, 0, 0),
  GeneB     = c(0, 0, 0, 0, 1, 1, 1, 1),
  "Blank-1" = c(1, 1, 0, 0, 1, 1, 0, 0)
)
storage.mode(codebook) <- "integer"
flip <- function(b, bits) {b[bits] <- 1L - b[bits]; b}
A <- codebook["GeneA", ]
reads <- rbind(
  exact_A          = A,
  one_from_A       = flip(A, 3),          # 1 flip from A, 3 from the blank
  tied_A_and_blank = flip(A, c(3, 5)),    # 2 flips from A, 2 from the blank
  one_from_blank   = flip(A, c(3, 4, 5)), # 3 flips from A, 1 from the blank
  far_from_all     = flip(A, c(1, 8))     # 2 flips from A, 6 from each of the others
)
lookup <- function(maxHam) {
  out <- flipFISH:::correction_lookup_test(codebook, as.integer(maxHam), reads)
  names(out) <- rownames(reads)
  out
}

test_that("a read is corrected to the nearest barcode within maxHam, when exactly one is nearest", {
  at3 <- lookup(3)
  expect_equal(at3[["exact_A"]], 1L)
  # Within maxHam of two barcodes, but nearer to one of them: corrected to the nearer
  expect_equal(at3[["one_from_A"]], 1L)
  expect_equal(at3[["one_from_blank"]], 3L)
  # Within maxHam of one barcode only
  expect_equal(at3[["far_from_all"]], 1L)
})

test_that("a read tied between two nearest barcodes is undecodable", {
  expect_true(is.na(lookup(3)[["tied_A_and_blank"]]))
  expect_true(is.na(lookup(2)[["tied_A_and_blank"]]))
})

test_that("a read farther than maxHam from every barcode is undecodable", {
  at1 <- lookup(1)
  expect_equal(at1[["exact_A"]], 1L)
  expect_equal(at1[["one_from_A"]], 1L)
  expect_equal(at1[["one_from_blank"]], 3L)
  expect_true(all(is.na(at1[c("tied_A_and_blank", "far_from_all")])))
  # With maxHam = 0 only exact matches are decoded
  at0 <- lookup(0)
  expect_equal(at0[["exact_A"]], 1L)
  expect_true(all(is.na(at0[-1])))
})

test_that("up to floor((d_min - 1)/2), raising maxHam never changes what a read is corrected to", {
  # d_min = 4 here, so at maxHam = 1 no read can be within maxHam of two barcodes; every read
  # decoded at maxHam = 1 must be decoded to the same barcode at any larger maxHam.
  at1 <- lookup(1); at3 <- lookup(3)
  expect_equal(at3[!is.na(at1)], at1[!is.na(at1)])
})

test_that("the default maxHam is floor((d_min - 1)/2), and values up to d_min - 1 are allowed", {
  STdata <- data.frame(
    rates    = c(2, 1, 0.1),
    variance = c(4, 2, 0.2),
    counts   = c(2000, 1000, 100),
    row.names = rownames(codebook)
  )
  cb <- as.data.frame(codebook)
  expect_equal(flipFISH:::check_data(STdata, cb, NULL, NULL)$maxHam, 1)
  expect_equal(flipFISH:::check_data(STdata, cb, NULL, 3)$maxHam, 3)
  expect_error(flipFISH:::check_data(STdata, cb, NULL, 4), "less than the minimum Hamming distance")
  # A codebook with minimum distance 2 can't support error correction without ambiguity
  cb2 <- cb; cb2["GeneB", ] <- c(1, 1, 1, 0, 1, 0, 0, 0)
  expect_equal(flipFISH:::check_data(STdata, cb2, NULL, NULL)$maxHam, 0)
})
