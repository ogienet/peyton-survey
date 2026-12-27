"""Makes the PDF of the paper from paper.md.

    pip install typst pypandoc_binary font-source-sans-pro font-source-serif-pro
    python make_pdf.py

For a new version change the text in paper.md, add a paragraph "Changes in version ..." near its end, and raise VERSION and DAY here."""
import re, os, sys, glob, shutil, datetime
import pypandoc, typst
VERSION = '2'; DAY = datetime.date(2026, 12, 27); RELEASE = 6
TITLE = 'The Peyton Survey VI: dim lobes, wide glows and steep radio clouds in the LOFAR sky'
PRE = '#set document(title: "@TITLE@", author: "Jason Peyton", date: datetime(year: @Y@, month: @M@, day: @D@))\n#set page(paper: "us-letter", margin: (x: 0.75in, top: 0.8in, bottom: 0.85in), footer: context align(center, text(size: 8.5pt, fill: rgb("#777777"))[Peyton Survey, @DATE@, @VERSION@ · candidates, not confirmed · #counter(page).display()]))\n#set text(font: "Source Sans Pro", size: 11pt, lang: "en", region: "US", hyphenate: false)\n#set par(justify: false, leading: 0.62em, spacing: 0.95em)\n#show link: it => text(fill: rgb("#1155cc"), it)\n#show heading: set text(font: "Source Serif Pro", weight: "regular")\n#show heading.where(level: 1): it => block(above: 1.55em, below: 0.75em, sticky: true, text(size: 16pt, it.body))\n#show figure.caption: it => block(width: 100%, align(left, text(size: 9.5pt, it.body)))\n#show figure.where(kind: table): set figure.caption(position: top)\n#show figure.where(kind: table): set block(breakable: false)\n#show figure.where(kind: image): set figure(placement: auto)\n#set figure(gap: 0.8em)\n#set table(stroke: (x, y) => (top: if y == 0 { 0.5pt + rgb("#cccccc") }, bottom: 0.5pt + rgb("#d9d9d9")), fill: (x, y) => if y == 0 { rgb("#f2f2f2") }, inset: (x: 4pt, y: 4pt))\n#show table: set text(size: 8.8pt)\n#show table: set par(leading: 0.5em)\n#show table.cell.where(y: 0): strong\n#set list(indent: 0.6em, body-indent: 0.6em, spacing: 0.7em)\n#let horizontalrule = line(length: 100%, stroke: 0.5pt + gray)\n#block(below: 1.0em, text(font: "Source Serif Pro", size: 21pt)[@TITLE@])\n#block(below: 0.45em)[@DATE@ · @VERSION@ · Jason Peyton · ORCID #link("https://orcid.org/0009-0000-3123-2144")[0009-0000-3123-2144]]\n#block(below: 0.4em)[Peyton Survey, Long Beach, California · ogiebo\\@gmail.com]\n'
here = os.path.dirname(os.path.abspath(__file__)); os.chdir(here)
text = open('paper.md', encoding='utf-8').read(); made = []
if not os.path.isdir('figures'):                    # the figures of the data package: 'Figure 1 ....jpg' and so on
    os.mkdir('figures')
    for f in re.findall(r'\]\((figures/fig(\d)_\w+\.jpg)\)', text): shutil.copyfile(glob.glob(f'../../figures/Figure {f[1]} *.jpg')[0], f[0]); made.append(f[0])
date = f'{DAY:%B} {DAY.day}, {DAY.year}'; ver = 'draft' if VERSION == 'DRAFT' else f'version {VERSION}'
pre = PRE.replace('@TITLE@', TITLE).replace('@DATE@', date).replace('@VERSION@', ver).replace('@Y@', str(DAY.year)).replace('@M@', str(DAY.month)).replace('@D@', str(DAY.day))
b = pypandoc.convert_text(text, 'typst', format='markdown+pipe_tables+implicit_figures+link_attributes-smart', extra_args=['--wrap=none'])
parts = re.split(r'(?=#figure\()', b); o = []
for p in parts:                                   # tables 2, 3 and 5 may float to the top or the foot of a page
    if p.startswith('#figure(') and 'kind: table' in p and re.search(r'#strong\[Table [235]\.\]', p): p = p.replace('kind: table', 'kind: table, placement: auto', 1)
    o.append(p)
b = ''.join(o); i = b.index('= References'); b = b[:i] + '#set text(size: 9.5pt)\n#set list(spacing: 0.5em)\n' + b[i:]
open('paper.typ', 'w', encoding='utf-8').write(pre + '\n' + b)
fonts = sorted({os.path.dirname(x) for s in sys.path if s.endswith(('site-packages', 'dist-packages')) for x in glob.glob(s + '/**/*.ttf', recursive=True)})
out = os.path.join('..', f'Peyton Survey Data Release {RELEASE} paper.pdf'); typst.compile('paper.typ', output=out, root='.', font_paths=fonts); os.remove('paper.typ')
if made: shutil.rmtree('figures')
print(out, os.path.getsize(out))
