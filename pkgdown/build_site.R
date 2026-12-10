pkg <- pkgdown::as_pkgdown(".")
pkgdown::clean_site(pkg)
pkgdown::init_site(pkg)

# pkgdown writes Quarto articles into the same subdirectories as their sources.
articles <- pkg$vignettes
fs::dir_create(file.path(pkg$dst_path, unique(dirname(articles$file_out))))
pkgdown::build_site_github_pages(pkg, clean = FALSE, new_process = FALSE, install = FALSE)

# pkgdown 2.2.1 links function names as if every article were directly in articles/.
for (i in which(articles$type == "qmd" & articles$depth > 1L)) {
  file <- file.path(pkg$dst_path, articles$file_out[i])
  page <- xml2::read_html(file, encoding = "UTF-8")
  links <- xml2::xml_find_all(page, "//code//a[starts-with(@href, '../reference/')] | //pre//a[starts-with(@href, '../reference/')]")
  if (length(links)) {
    href <- xml2::xml_attr(links, "href")
    xml2::xml_set_attr(links, "href", paste0(strrep("../", articles$depth[i] - 1L), href))
    xml2::write_html(page, file, format = FALSE)
  }
}
