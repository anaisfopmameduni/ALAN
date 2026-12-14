outcomes <- c(obesity_status = "Obesity")
table_no <- 2
source("alan_main_models.R")

table2 <- make_word_table(make_display_data("Obesity"))

word_doc <- officer::read_docx()
word_doc <- officer::body_set_default_section(word_doc, landscape_section)
word_doc <- officer::body_add_par(
  word_doc,
  "Table 2. Associations of indoor and outdoor ALAN with obesity",
  style = "Normal")
word_doc <- flextable::body_add_flextable(word_doc, value = table2)
print(word_doc, target = "output/Table2_ALAN_obesity.docx")

table2