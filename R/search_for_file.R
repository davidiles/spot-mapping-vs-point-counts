# small helper functions to help with recursive directory searching
search_for_file = function(dirs, filename) {
  
  all_files = file.path(dirs, filename)
  all_files[file.exists(all_files)]
  
}