import io,re,base64,subprocess,sys,os
os.chdir(os.path.dirname(os.path.abspath(__file__)))
CSS=r'''
:root{--ink:#191919;--sec:#5d5d5d;--line:#e3e3e3;--accent:#257de0;--surface:#ffffff;--soft:#f7f7f6}
*{box-sizing:border-box}
body{background:var(--soft);color:var(--ink);margin:0;
 font-family:"Iowan Old Style","Palatino Linotype",Palatino,Georgia,serif;
 font-size:17px;line-height:1.72;-webkit-font-smoothing:antialiased}
main{max-width:860px;margin:0 auto;padding:72px 30px 120px;background:var(--surface);
 box-shadow:0 0 0 1px rgba(0,0,0,.05)}
h1{font-size:2.05rem;line-height:1.26;margin:0 0 .5em;letter-spacing:-.015em;font-weight:600}
h2{font-size:1.38rem;margin:3.2em 0 .85em;padding-bottom:.35em;border-bottom:1px solid var(--line);
 letter-spacing:-.01em;font-weight:600}
h3{font-size:1.1rem;margin:2.4em 0 .7em;font-weight:600}
p{margin:0 0 1.15em}
hr{border:0;border-top:1px solid var(--line);margin:3em 0}
strong{font-weight:600}
code{font-family:ui-monospace,"SF Mono",Menlo,monospace;font-size:.88em;background:var(--soft);
 padding:.12em .38em;border-radius:4px}
sub{font-size:.72em}
table{border-collapse:collapse;width:100%;margin:1.6em 0 2em;font-size:.86rem;
 font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",sans-serif;line-height:1.5}
th{text-align:left;font-weight:600;border-bottom:1.5px solid var(--ink);padding:.6em .7em;
 vertical-align:bottom}
td{border-bottom:1px solid var(--line);padding:.55em .7em;vertical-align:top}
td:nth-child(n+2),th:nth-child(n+2){text-align:right}
tr:last-child td{border-bottom:1.5px solid var(--ink)}
img{max-width:100%;display:block;margin:2em auto .6em;
 border:1px solid var(--line);border-radius:6px;background:#fff}
ul,ol{margin:0 0 1.15em;padding-left:1.4em}
li{margin:.3em 0}
.meta{font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",sans-serif;font-size:.84rem;
 color:var(--sec);margin:-.2em 0 2.6em;line-height:1.7}
#refs p{font-size:.88rem;line-height:1.6;padding-left:2.2em;text-indent:-2.2em;margin-bottom:.85em}
@media(max-width:700px){body{font-size:16px}main{padding:44px 20px 80px}
 table{font-size:.78rem}td,th{padding:.45em .4em}}
@media print{body{background:#fff}main{box-shadow:none;max-width:none;padding:0}}
'''
MARK=['FIGPLACEHOLDERALPHA','FIGPLACEHOLDERBETA','FIGPLACEHOLDERGAMMA']
src=io.open('manuscript_draft.md',encoding='utf-8').read()
for i,n in enumerate((1,2,3)):
    pat = r'(\*\*Fig\. %d\.\*\*)' % n
    assert re.search(pat, src), '캡션 **Fig. %d.** 를 찾을 수 없음' % n
    src = re.sub(pat, MARK[i] + r'\n\n\1', src, count=1)
io.open('_t.md','w',encoding='utf-8').write(src)
subprocess.run(['pandoc','_t.md','-f','markdown-citations+subscript','-t','html5','-o','_t.html'],check=True)
h=io.open('_t.html',encoding='utf-8').read()
for i,n in enumerate((1,2,3)):
    assert MARK[i] in h, 'marker %d lost'%n
    b64=base64.b64encode(open('Fig%d.png'%n,'rb').read()).decode()
    h=h.replace('<p>%s</p>'%MARK[i],'<img src="data:image/png;base64,%s" alt="Fig. %d">'%(b64,n))
    assert MARK[i] not in h, 'marker %d not wrapped in <p>'%n
h=h.replace('<h2 id="references">References</h2>','<h2 id="references">References</h2>\n<div id="refs">')+'\n</div>'
out=('<!DOCTYPE html>\n<html lang="en"><head><meta charset="utf-8">\n'
 '<meta name="viewport" content="width=device-width, initial-scale=1">\n'
 '<title>An inoculum-availability rule for pepper anthracnose \u2014 manuscript draft</title>\n'
 '<style>'+CSS+'</style></head><body><main>\n'
 '<p class="meta">Manuscript draft &middot; pepper anthracnose prediction model &middot; '
 'pepperAnthracnoseRisk v4.0<br>Savings from 109 sprayed farms (2026); safety from 100 farm-seasons '
 'with a recorded onset date (2025 and 2026).</p>\n'+h+'\n</main></body></html>')
io.open('manuscript_draft.html','w',encoding='utf-8').write(out)
for f in ('_t.md','_t.html'): os.remove(f)
print('HTML %.2f MB, 그림 3개 내장'%(len(out)/1e6))
