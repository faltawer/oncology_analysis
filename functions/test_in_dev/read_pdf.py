from tika import parser
raw = parser.from_file(r'C:\Users\florian\Documents\test.pdf')
print(raw['content'])

from pypdf import PdfReader
reader = PdfReader(r'C:\Users\florian\Documents\test_2.pdf')
text = ""
for page in reader.pages:
    text += page.extract_text() + "\n"

dfs = tabula.read_pdf(r'C:\Users\florian\Documents\test_2.pdf', pages='all', area='all')
tables = tabula.read_pdf(r'C:\Users\florian\Documents\test_2.pdf', pages='all', lattice=False, stream=True)