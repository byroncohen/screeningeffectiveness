# Load all model and analysis code for tests
for (f in list.files(file.path("..", "..", "R"), pattern = "\\.R$", full.names = TRUE)) source(f, local = FALSE)
for (f in list.files(file.path("..", "..", "analysis", "R"), pattern = "\\.R$", full.names = TRUE)) source(f, local = FALSE)
