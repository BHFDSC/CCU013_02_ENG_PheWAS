


#function to split df in small df based on input n df

split_into_1k_new <-function(df_res, #df to split
                         n_files, # n files to output
                         str_file, # str to add to file name
                         str_time_id # time id to add to file name (e.g. '_May5_') 
                         ){
  
  nrows <- nrow(df_res)
  print(nrows)
  ncsv <- n_files
  print(ncsv)
  
  df_res$group <- 1:nrows %% ncsv + 1
  print(df_res)
  output_list <- split(df_res, list(df_res$group))
  
  for (group in names(output_list)){
    
    print(group)
    
    write.csv(output_list[[group]], row.names = FALSE, paste0("PATH/TO/EXPORT", str_file, str_time_id, group, ".csv"))
  }
  
}

