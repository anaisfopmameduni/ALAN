outcomes <- c(diabetes_binary = "Diabetes")
table_no <- 3
source("alan_main_models.R")

table3 <- make_word_table(make_display_data("Diabetes"))

word_doc <- officer::read_docx()
word_doc <- officer::body_set_default_section(word_doc, landscape_section)
word_doc <- officer::body_add_par(
  word_doc,
  "Table 3. Associations of indoor and outdoor ALAN with diabetes",
  style = "Normal")
word_doc <- flextable::body_add_flextable(word_doc, value = table3)
print(word_doc, target = "output/Table3_ALAN_diabetes.docx")

table3