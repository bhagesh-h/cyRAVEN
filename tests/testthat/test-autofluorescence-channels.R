# Alexa Fluor stains share the "AF" prefix with extracted autofluorescence
# channels. The names below are Sony ID7000 spellings: $PnN
# "[AF color 2]-A" has $PnS "AF color 2 - Area", while $PnN "AF488-A" and
# "AF700-A" are Alexa Fluor stains.

test_that("extracted autofluorescence channels are recognised in every spelling", {
  af <- c("[AF color 2]-A", "[AF color 3] - Area", "AF color 2 - Area",
          "AF-A", "AF", "AF_1", "[AF]-A", "Autofluorescence", "unmixing residual")
  expect_true(all(cyRAVEN:::is_autofluorescence_channel(af)))
})

test_that("Alexa Fluor stains are never taken for autofluorescence", {
  stains <- c("AF488-A", "AF700-A", "AF647", "AF 488", "Alexa Fluor 700-A",
              "TIM-3", "CTLA-4", "AF488", "CD3")
  hit <- cyRAVEN:::is_autofluorescence_channel(stains)
  # "AF 488" is the one ambiguous spelling: a space after AF reads as a word
  # boundary. It is not how any instrument writes an Alexa Fluor channel, so it
  # is pinned here as matching rather than left to drift unnoticed.
  expect_equal(stains[hit], "AF 488")
})

test_that("the suggested --ignore-channels glob spares Alexa Fluor channels", {
  sym <- c("AF color 2 - Area", "[AF color 3] - Area", "AF488-A", "AF700-A",
           "TIM-3", "CTLA-4")
  hit <- cyRAVEN:::ignore_channel_match(sym, "[AF color*")
  expect_equal(sym[hit], "[AF color 3] - Area")
  hit2 <- cyRAVEN:::ignore_channel_match(sym, "*AF color*")
  expect_equal(sym[hit2], c("AF color 2 - Area", "[AF color 3] - Area"))
})

test_that("the pattern cyRAVEN suggests drops the ID7000 AF channels and nothing else", {
  # Resolved ID7000 names: the bracket is in $PnN only.
  sym <- c("AF color 2 - Area", "AF color 3 - Area", "TIM-3", "CTLA-4", "CD3")
  pat <- cyRAVEN:::af_ignore_patterns(sym[cyRAVEN:::is_autofluorescence_channel(sym)])
  expect_equal(pat, "*AF color*")
  expect_equal(sym[cyRAVEN:::ignore_channel_match(sym, pat)],
               c("AF color 2 - Area", "AF color 3 - Area"))
  # A file without $PnS resolves to the bracketed $PnN; the same pattern holds.
  expect_true(all(cyRAVEN:::ignore_channel_match(c("[AF color 2]-A", "[AF color 3] - Area"), pat)))
  # Other autofluorescence names are listed exactly, not globbed.
  expect_equal(cyRAVEN:::af_ignore_patterns(c("AF color 2 - Area", "AF-A")),
               c("*AF color*", "AF-A"))
  expect_length(cyRAVEN:::af_ignore_patterns(character(0)), 0L)
})
