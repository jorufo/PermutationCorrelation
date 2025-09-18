check_positive_integer <- function(n) {
  name <- deparse(substitute(n))
  if (!is.numeric(n)) 
    stop(sprintf("Argument '%s' must be numeric.", name))
  if (length(n) != 1) 
    stop(sprintf("Argument '%s' must be a single value.", name))
  if (!is.finite(n)) 
    stop(sprintf("Argument '%s' must be finite.", name))
  if (n <= 0) 
    stop(sprintf("Argument '%s' must be greater than 0.", name))
  # Require storage mode = integer, or a double without a decimal point
  if (!(is.integer(n) || (is.double(n) && floor(n) == n && !grepl("\\.", format(n, scientific = FALSE))))) {
    stop(sprintf("Argument '%s' must be written as an integer literal (e.g. 7, not 7.0).", name))
  }
  return(TRUE)
}


check_scope <- function(scope) {
  # Must be character
  if (!is.character(scope)) {
    stop(sprintf("Argument `scope` must be a character string.", name))
  }
  
  # Must be length 1
  if (length(scope) != 1) {
    stop(sprintf("Argument `scope` must be a single value.", name))
  }
  
  # Must be either "global" or "local"
  if (!(scope %in% c("global", "local"))) {
    stop(sprintf("Argument `scope` must be either 'global' or 'local'. Got: %s", scope))
  }
  
  return(TRUE)
}


validate_outfile_prefix <- function(x) {
  
  if(!is.character(x))
    stop(sprintf("`outfile_prefix` must be composed of characters."))
  
  # Illegal symbols: < > : " / \ | ? *
  bad_sym <- grepl('[<>:"/\\\\|?*]', x, perl = TRUE)
  
  if(bad_sym)
    stop(sprintf('`outfile_prefix` cannot contain any of the following characters: [<>:"/\\\\|?*]'))
  
  return(TRUE)
}


validate_inputs <- function (
    df,
    selections,
    group_column_index,
    scope,
    outfile_prefix,
    seed,
    table_count,
    sample_count
) {
  
  # Validate properties of `df`
  if (!is.data.frame(df))
    stop("`df` must be a data.frame.")
  
  # Ensure the specified index of `df`'s group column is within
  #  the range of column indices
  if (is.numeric(group_column_index)) {
    if (group_column_index < 1 || group_column_index > ncol(df))
      stop("`group_column_index` is out of range.")
    group_column <- df[[group_column_index]]
  } else {
    stop("`group_column_index` must be a numeric value.")
  }
  
  # Ensure there are at least two columns of data in `df`, after
  # accounting for the group column
  if (ncol(df)-1 < 2L) {
    stop("Need at least two numeric columns (excluding the group column) to compute correlations.")
  }
  
  # Ensure there are no NA values in `df`'s group column
  if (any(is.na(group_column)))
    stop("Group column has one or more NA value.")
  
  # Trim any white space from the group names
  cleaned_group_column <- trimws(as.character(group_column))
  rm(group_column)
  
  # Validate the properties of `selections`
  # Ensure `selections` is a 2 column data.frame 
  if (!is.data.frame(selections) || ncol(selections) < 2) {
    stop("`selections` must be a two-column data.frame with columns 'group' and 'size'.")
  }
  
  # Get the index of the `group` and `size` columns
  selection_column_names <- tolower(names(selections))
  group_index <- match("group", selection_column_names)
  size_index <- match("size",  selection_column_names)
  rm(selection_column_names)
  
  # Ensure that `selections` has `group` and `size` entries
  if (is.na(group_index) || is.na(size_index))
    stop("`selections` must have columns named 'group' and 'size' (case-insensitive).")
  
  # Ensure there are no NA or empty entries for `selections$groups`
  group_names_list <- trimws(as.character(selections[[group_index]]))
  group_sizes_list  <- selections[[size_index]]
  if (anyNA(group_names_list) || any(group_names_list == ""))
    stop("All entries in `selections$group` must be non-empty.")
  
  # Ensure there are no duplicate entries for `selections$groups`
  if (any(duplicated(group_names_list)))
    stop("Duplicate group names found in `selections$group`.")
  
  # Ensure selections$size consists of integers >= 3 and <= available rows
  counts <- table(cleaned_group_column)
  is_int_and_gte3 <- function(x) is.finite(x) && x == as.integer(x) && x >= 3
  for (i in seq_along(group_names_list)) {
    g <- group_names_list[i]
    k <- group_sizes_list[i]
    if (!is_int_and_gte3(k))
      stop(sprintf("Size for '%s' must be an integer >= 3. Got %s.", g, as.character(k)))
    if (k > counts[[g]])
      stop(sprintf("Size for '%s' (%d) exceeds available rows in group (%d).",
                   g, as.integer(k), counts[[g]]))
  }
  rm(group_sizes_list)
  
  # Check that outfile_prefix does not have any invalid charcters
  validate_outfile_prefix(outfile_prefix)
  
  # Check if seed is valid
  if(!is.null(seed))
    check_positive_integer(seed)
  
  # Check if "global" or "local" has been selected
  check_scope(scope)
  
  # Ensure `table_count` is an integer greater than one
  check_positive_integer(table_count)
  
  # Ensure `sample_count` is an integer greater than one
  check_positive_integer(sample_count)
  
  list(valid = TRUE, cleaned_group_column = cleaned_group_column, group_names_list = group_names_list)
  
}



# ' Run correlations on samples of fixed-size subsets from specified groups of a data.frame
# ' @param df data.frame with the group column (factor/character) indicated by `group_column_index` (default first column)
# ' @param selections data.frame with exactly two columns: 'group' and 'size' (case-insensitive)
# '              Example:
# '                data.frame(group = c("UC","CHR-NC","CHR-C"), size = c(5,7,4))
# ' @param group_column_index integer index of the group column in `df` (default 1).
# ' @param scope string of either "global" or "local" which will dictate how permutation is conducted.
# '              If "global" is supplied, the entire data set will be permuted and permutations will be done
# '                within each group with each iteration.  If "local" is selected the permutation will only
# '                be done within each group (default "global").
# ' @param outfile_prefix string that will be prefixed to each file to distinguish output file names 
# '                so subsequent runs will not overwrite results from prior runs (default "correlation").
# ' @param seed optional integer for reproducibility (default NULL).
# ' @param table_count integer instructs how many times to run the correlation procedure, thus producing
# '               "table_count" unique result sets (default 1).
# ' @param sample_count integer instructing the number of times to perform permutation and correlation calculations
# '               per run (default 1).
# ' @return data.frame containing the sampled rows from each specified group, stored in a file in the current
# '               working directory, with the following file name format, where entries in {} are substituted
# '               {outfile_prefix}_{comma seperated list of group names}_{scope: global|local}_table_{1-n}_{pairs compaired}.csv
permuted_correlation <- function(
    df,
    selections,
    group_column_index = 1,
    scope = "global",
    outfile_prefix = "correlation",
    seed = NULL,
    table_count = 1,
    sample_count = 1
) {
  
  # Validate the inputs
  result = validate_inputs(
    df, 
    selections,
    group_column_index,
    scope,
    outfile_prefix,
    seed,
    table_count,
    sample_count
  )
  
  # Get the sanitized list of the group columns
  cleaned_group_column = result$cleaned_group_column
  group_names_list = result$group_names_list
  
  # Now that it is confirmed that `selections` is valid, map the groups
  #  to their respective sizes
  selections_df <- setNames(selections$size, selections$group)
  
  # Generate strings and lists needed for output
  group_names_string <- paste(selections$group, collapse = ",")
  data_column_indicies <- setdiff(seq_len(ncol(df)), group_column_index)
  data_column_names_list <- names(df[data_column_indicies])
  list_of_pairs <- apply(combn(data_column_names_list, 2), 2, function(x) paste(x, collapse = ","))
  
  # Generate a file for each possible correlation pair and each iteration of global sampling
  for (table in 1:table_count) {
    
    # Create the files for each of the pairs and write the file header
    files <- list()
    for (pair in list_of_pairs) {
      key <- pair
      value <- paste(outfile_prefix, group_names_string, scope, "table", table, pair, sep = "_")
      value <- paste(value, ".csv", sep="")
      files[[key]] <- file(value, open = "w", )
      line <- paste(rev(group_names_list), collapse = ",")
      writeLines(line, files[[pair]])
    }
    
    # Either permute the entire set or do not
    data_columns <-setdiff(seq_len(ncol(df)), group_column_index)
    if(scope == "global") {
    
      # Globally shuffle the list, keeping the group column intact
      sampled_indicies <-sample(nrow(df), replace = FALSE)
      df_permuted <-df
      
      df_permuted[, data_columns] <- df[sampled_indicies, data_columns, drop = FALSE]
      
      # Split the data.frame by group on the globally permuted data.frame
      df_split <- split(df_permuted, as.character(cleaned_group_column), drop = TRUE)
    } else {
      # Split the data.frame by group on the original data.frame
      df_split <- split(df, as.character(cleaned_group_column), drop = TRUE)
    }
    
    for(sample in 1:sample_count) {
    
      # Apply the sampling to each group, with replacement
      sampled_list <- lapply(group_names_list, function(g) {
        sub <- df_split[[g]]
        n_req <- selections_df[[g]]
        idx <- sample.int(nrow(sub), size = n_req, replace = TRUE)
        sub[idx, , drop = FALSE]
      })
      names(sampled_list) <- group_names_list
      
      # Bind the rows back together into a new data.frame
      subset <- do.call(rbind, sampled_list)
      rownames(subset) <- NULL
  
      # Prepare grouping vector from the sampled subset
      subset_grp_vec <- subset[[group_column_index]]
      
      # Ensure factors are not being used
      if (is.factor(subset_grp_vec)) subset_grp_vec <- as.character(subset_grp_vec)
      
      # Split row indices by group and calculate the correlations
      ix_by_group <- split(seq_len(nrow(subset)), subset_grp_vec)
      cor_by_group <- lapply(ix_by_group, function(ix) {
        sub_num <- subset[ix, data_columns, drop = FALSE]
        vars <- names(sub_num)
        out <- list()
        
        k <- 1
        for (i in seq_along(vars)) {
          for (j in seq_along(vars)) {
            # Skip self and duplicate pairs
            if (j <= i) next  
            r <- cor(sub_num[[i]], sub_num[[j]], 
                     use = "pairwise.complete.obs", method = "pearson")
            out[[k]] <- data.frame(
              var1 = vars[i],
              var2 = vars[j],
              correlation = r,
              stringsAsFactors = FALSE
            )
            k <- k + 1
          }
        }
        do.call(rbind, out)
      })
      
      # Name the list by group for clarity and return it
      names(cor_by_group) <- names(ix_by_group)
      
      # Convert by group arrangement to by pair arraignment
      long <- do.call(
        rbind,
        Map(function(d, g) {
          transform(d,
                    group = g,
                    key = paste(var1, var2, sep = ","))
        }, cor_by_group, names(cor_by_group))
      )
      cor_by_pair <- split(long[, c("group", "correlation")], long$key)
      rownames(cor_by_pair) <- NULL
  
      # For each group, and each pair, write the output to the correct file
      for(pair in names(cor_by_pair)) {
        vals <- cor_by_pair[[pair]]$correlation
        line <- paste(vals, collapse = ",")
        writeLines(line, files[[pair]])
      }
    }
    
    for (pairs in names(files)) {
      con <- files[[pairs]]
      if (inherits(con, "connection")) {
        if (isOpen(con)) close(con)
      } else {
        warning(sprintf("'%s' is not a connection; found class: %s", m, paste(class(con), collapse = ", ")))
      }
    }
  }
}

# 1. Specify the file path and file name 
file_path <- "C:/data.csv"

# 2. Read the file into a data.frame
df <- read.csv(file_path, stringsAsFactors = FALSE)

# 3. Specify each distinct group and its respective desired count in a data.frame
selections <- data.frame(
  group = c("UC", "CHR-NC", "CHR-C"),
  size  = c(5, 7, 5)
)

#4. Call the function that permutes the table and calculates the correlations
permuted_correlation(
    df,
    selections,
    table_count = 2,
    sample_count = 1000
)
