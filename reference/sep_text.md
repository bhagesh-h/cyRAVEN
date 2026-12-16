# Put the run's word into a text

`@@SEP@@` becomes the word, `@@Sep@@` the word with a capital.

## Usage

``` r
sep_text(x, word = getOption("cyRAVEN.separation", separation_word(NULL)))
```

## Arguments

- x:

  character vector

- word:

  the word; defaults to the one set by the report being written

## Value

character vector
