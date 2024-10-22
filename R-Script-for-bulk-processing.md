```r
library(httr2)
library(data.table)
library(jsonlite)

# Define the endpoint URL
url <- 'http://127.0.0.1:5001/get_delta_scores/'

# variants.tsv has columns
# - variant
# - chrom
# - pos
# - ref
# - alt
variants <- fread("variants.tsv", header = T, sep = "\t")

spliceai_predictions <- list()

for (variant_no in 1:nrow(variants)) {
  input_variant <- variants[variant_no, variant]
  message(input_variant)
  
  # Create the request body as a list
  request_body <- list(
    chrom = as.character(variants[variant_no, chrom]),
    pos = as.character(variants[variant_no, pos]),
    ref = as.character(variants[variant_no, ref]),
    alt = as.character(variants[variant_no, alt]),
    annotation = "grch38_custom",
    distance = 10000,
    mask = 0
  )
  
  # Make the HTTP request using httr2
  response <- request(url) |>
    req_headers(
      'Content-Type' = 'application/json',
    ) |>
    req_body_json(request_body) |>
    req_perform()
  
  # Convert the response to a data.table
  response_content <- response |>
    resp_body_json()
  
  response_dt <- rbindlist(response_content[[1]]$stats)
  
  sai_pred <- rbindlist(list(
    response_dt[abs(donor) >= 0.05,.(dist_from_variant,
                                     motif = 'Donor',
                                     ref = round(donor_ref, 2),
                                     alt = round(donor_alt, 2),
                                     delta = round(donor, 2))],
    response_dt[abs(acceptor) >= 0.05,.(dist_from_variant,
                                     motif = 'Acceptor',
                                     ref = round(acceptor_ref, 2),
                                     alt = round(acceptor_alt, 2),
                                     delta = round(acceptor, 2))]
  ))
  
  spliceai_predictions[[input_variant]] <- sai_pred
}

results <- rbindlist(spliceai_predictions, idcol = 'variant')

fwrite(results, "~/variants_splicesight_results.tsv", sep = "\t", row.names = F)

openxlsx2::write_xlsx(results, "~/variants_splicesight_results.xlsx")
```