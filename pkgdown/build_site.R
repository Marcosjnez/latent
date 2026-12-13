pkg <- pkgdown::as_pkgdown(".")
pkgdown::clean_site(pkg)
pkgdown::init_site(pkg)

# pkgdown writes Quarto articles into the same subdirectories as their sources.
articles <- pkg$vignettes
fs::dir_create(file.path(pkg$dst_path, unique(dirname(articles$file_out))))
pkgdown::build_site_github_pages(pkg, clean = FALSE, new_process = FALSE, install = FALSE)

for (i in which(articles$type == "qmd")) {
  file <- file.path(pkg$dst_path, articles$file_out[i])
  page <- xml2::read_html(file, encoding = "UTF-8")

  # Quarto can move the title out of pkgdown's header. The two h1 elements
  # then cause pkgdown to demote every section by one level.
  empty <- xml2::xml_find_all(page, "//main/div[@class='page-header']/h1[not(node())]")
  title <- xml2::xml_find_all(page, "//main/header[@id='title-block-header']/h1")
  if (length(empty) == 1L && length(title) == 1L) {
    xml2::xml_replace(empty[[1]], title[[1]])
    xml2::xml_remove(xml2::xml_parent(title))
    sections <- xml2::xml_find_all(page, "//main/section[@class='section level3'][h3]")
    if (length(sections)) {
      xml2::xml_set_attr(sections, "class", "section level2")
      for (level in 3:6) {
        headings <- xml2::xml_find_all(sections, paste0(".//h", level))
        xml2::xml_set_name(headings, paste0("h", level - 1L))
      }
    }
  }

  # pkgdown 2.2.1 links function names as if every article were directly in articles/.
  if (articles$depth[i] > 1L) {
    links <- xml2::xml_find_all(page, "//code//a[starts-with(@href, '../reference/')] | //pre//a[starts-with(@href, '../reference/')]")
    if (length(links)) {
      href <- xml2::xml_attr(links, "href")
      xml2::xml_set_attr(links, "href", paste0(strrep("../", articles$depth[i] - 1L), href))
    }
  }
  xml2::write_html(page, file, format = FALSE)
}

# pkgdown makes script paths absolute on the 404 page, even for the inline
# MathJax configuration, which has no src attribute.
file <- file.path(pkg$dst_path, "404.html")
page <- xml2::read_html(file, encoding = "UTF-8")
config <- xml2::xml_find_all(page, "//script[contains(., 'window.MathJax') and @src]")
if (length(config)) {
  xml2::xml_set_attr(config, "src", NULL)
  xml2::write_html(page, file, format = FALSE)
}
