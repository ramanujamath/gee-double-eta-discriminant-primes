# Tools

- `extract.py`, `bbox_lines.py`: rebuild `verification/data/certificate.json` from the draft PDF
  (needs poppler's `pdftotext`). Superscript tokens are recovered from word heights:
  `pdftotext -bbox draft.pdf all.html && python3 tools/extract.py all.html certificate.json`
- `make_tables.py`: regenerate `manuscript/certificate_tables.tex` from the JSON data.
