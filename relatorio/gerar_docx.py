"""Gera relatorio.docx a partir de relatorio.tex.

Requer pandoc, pdflatex e pdftoppm. Rode antes `pdflatex relatorio.tex` (duas vezes) para que o
relatorio.aux tenha a numeração final; o .docx reaproveita a mesma numeração de seções,
figuras, tabelas, equações e referências do PDF.

Uso (dentro de relatorio/):
    python gerar_docx.py
"""
import re
import shutil
import subprocess
import tempfile
import zipfile
from pathlib import Path

AQUI = Path(__file__).resolve().parent
TEX = (AQUI / 'relatorio.tex').read_text(encoding='utf-8')
AUX = (AQUI / 'relatorio.aux').read_text(encoding='utf-8')
SAIDA = AQUI / 'relatorio.docx'
TITULO = 'Alocação de Recursos de Cibersegurança com QAOA: avaliação experimental de um problema alinhado ao ODS 16'
SUBTITULO = 'Relatório técnico — Exercício de Otimização Quântica Aplicada (OQA) 2026/2'
DATA = '30 de novembro de 2026'

ROTULOS = dict(re.findall(r'\\newlabel\{([^}]*)\}\{\{([^}]*)\}', AUX))


def fecha(s, i):
    """Índice logo após a chave que fecha a chave aberta em s[i]."""
    assert s[i] == '{', s[i:i + 30]
    nivel = 0
    for j in range(i, len(s)):
        if s[j] == '{' and s[j - 1] != '\\':
            nivel += 1
        elif s[j] == '}' and s[j - 1] != '\\':
            nivel -= 1
            if nivel == 0:
                return j + 1
    raise ValueError('chave sem fechamento')


def trocar_comando(s, nome, f):
    """Substitui \\nome{arg} por f(arg), respeitando chaves aninhadas."""
    padrao = re.compile(r'\\' + nome + r'\{')
    pos = 0
    while True:
        m = padrao.search(s, pos)
        if not m:
            return s
        ini_arg = m.end() - 1
        fim = fecha(s, ini_arg)
        novo = f(s[ini_arg + 1:fim - 1])
        s = s[:m.start()] + novo + s[fim:]
        pos = m.start() + len(novo)


def figura_pipeline(s):
    """Compila o diagrama TikZ isoladamente e troca-o por uma imagem PNG."""
    ini = s.index('\\begin{tikzpicture}')
    fim = s.index('\\end{tikzpicture}') + len('\\end{tikzpicture}')
    preambulo = '\n'.join(l for l in TEX.split('\\begin{document}')[0].splitlines()
                          if l.startswith(('\\usepackage[T1]', '\\usepackage[utf8]', '\\usepackage{lmodern}',
                                           '\\usepackage{amsmath', '\\usepackage{xcolor}', '\\usepackage{tikz}',
                                           '\\usetikzlibrary', '\\definecolor', '\\newcommand{\\P')))
    doc = ('\\documentclass[border=4pt]{standalone}\n' + preambulo.replace('\\usepackage[utf8]{inputenc}', '') +
           '\n\\begin{document}\n' + s[ini:fim] + '\n\\end{document}\n')
    with tempfile.TemporaryDirectory() as tmp:
        (Path(tmp) / 'pipeline.tex').write_text(doc, encoding='utf-8')
        subprocess.run(['pdflatex', '-interaction=nonstopmode', '-halt-on-error', 'pipeline.tex'], cwd=tmp,
                       check=True, stdout=subprocess.DEVNULL)
        subprocess.run(['pdftoppm', '-r', '300', '-png', '-singlefile', 'pipeline.pdf', str(AQUI / 'figuras' / 'pipeline')],
                       cwd=tmp, check=True)
    return s[:ini] + '\\includegraphics[width=\\linewidth]{figuras/pipeline.png}' + s[fim:]


def longtable_para_tabular(s):
    """Converte a longtable (cabeçalho repetido por página) em uma tabela simples."""
    ini = s.index('{\\footnotesize\n\\begin{longtable}')
    fim = s.index('\\end{longtable}\n}') + len('\\end{longtable}\n}')
    bloco = s[ini:fim]
    spec_ini = bloco.index('\\begin{longtable}') + len('\\begin{longtable}')
    spec_fim = fecha(bloco, spec_ini)
    spec = bloco[spec_ini + 1:spec_fim - 1]
    cap_ini = bloco.index('\\caption{')
    cap_fim = fecha(bloco, cap_ini + len('\\caption'))
    legenda = bloco[cap_ini:cap_fim]
    rotulo = re.search(r'\\label\{[^}]*\}', bloco).group(0)
    cabecalho = bloco[bloco.index('\\toprule') + len('\\toprule'):bloco.index('\\midrule')].strip()
    corpo = bloco[bloco.index('\\endfoot') + len('\\endfoot'):bloco.index('\\end{longtable}')].strip()
    novo = ('\\begin{table}\n' + legenda + rotulo + '\n\\begin{tabular}{' + spec + '}\n\\toprule\n' + cabecalho +
            '\n\\midrule\n' + corpo + '\n\\bottomrule\n\\end{tabular}\n\\end{table}')
    return s[:ini] + novo + s[fim:]


def legendas_numeradas(s):
    """Prefixa 'Figura N:' / 'Tabela N:' com a numeração do PDF."""
    saida, pos = [], 0
    for m in re.finditer(r'\\caption\{', s):
        if m.start() < pos:
            continue
        fim = fecha(s, m.end() - 1)
        rot = re.match(r'\s*\\label\{([^}]*)\}', s[fim:])
        if not rot:  # o rótulo pode vir antes da legenda
            rot = re.search(r'\\label\{([^}]*)\}', s[max(0, m.start() - 200):m.start()])
        chave = rot.group(1)
        tipo = 'Figura' if chave.startswith('fig:') else 'Tabela'
        saida.append(s[pos:m.end()] + f'{tipo} {ROTULOS[chave]}: ')
        pos = m.end()
    saida.append(s[pos:])
    return ''.join(saida)


def equacoes_numeradas(s):
    """Converte equation/gather numerados em matemática exibida com o número do PDF ao lado."""
    contador = 0

    def numerar(linha):
        nonlocal contador
        linha = re.sub(r'\\label\{[^}]*\}', '', linha)
        if '\\nonumber' in linha:
            return linha.replace('\\nonumber', '')
        contador += 1
        return linha.rstrip().rstrip(',').rstrip('.') + f'\\qquad ({contador})'

    def sub(m):
        amb, corpo = m.group(1), m.group(2)
        if amb == 'equation':
            return '\\[' + numerar(corpo.strip()) + '\\]'
        linhas = [numerar(l) for l in corpo.split('\\\\')]
        return '\\begin{gather*}' + '\\\\'.join(linhas) + '\\end{gather*}'

    return re.sub(r'\\begin\{(equation|gather)\}(.*?)\\end\{\1\}', sub, s, flags=re.S)


def secoes_numeradas(s):
    """Escreve o número de cada seção no título (1, 1.1, ..., A, B) e remove a numeração automática."""
    corpo_ini = s.index('\\begin{document}')
    apendice = s.index('\\appendix')
    sec = sub = ap = 0
    atual = ''
    saida, pos = [], corpo_ini
    for m in re.finditer(r'\\(section|subsection)\{', s[corpo_ini:]):
        ini = corpo_ini + m.start()
        fim = fecha(s, corpo_ini + m.end() - 1)
        titulo = s[corpo_ini + m.end():fim - 1]
        if m.group(1) == 'section':
            if ini > apendice:
                ap += 1
                atual = chr(ord('A') + ap - 1)
            else:
                sec += 1
                atual = str(sec)
            sub = 0
            novo = f'\\section*{{{atual} {titulo}}}'
        else:
            sub += 1
            novo = f'\\subsection*{{{atual}.{sub} {titulo}}}'
        saida.append(s[pos:ini] + novo)
        pos = fim
    saida.append(s[pos:])
    return s[:corpo_ini] + ''.join(saida)


def sem_texorpdfstring(s):
    """\\texorpdfstring{A}{B} -> A."""
    while '\\texorpdfstring{' in s:
        ini = s.index('\\texorpdfstring{')
        fim1 = fecha(s, ini + len('\\texorpdfstring'))
        fim2 = fecha(s, fim1)
        s = s[:ini] + s[ini + len('\\texorpdfstring{'):fim1 - 1] + s[fim2:]
    return s


def referencias(s):
    """Troca \\cite por [n] e a thebibliography por uma lista numerada simples."""
    chaves = re.findall(r'\\bibitem\{([^}]*)\}', s)
    num = {k: i + 1 for i, k in enumerate(chaves)}
    s = re.sub(r'\\cite\{([^}]*)\}', lambda m: '[' + ', '.join(str(num[k.strip()]) for k in m.group(1).split(',')) + ']', s)
    ini = s.index('\\begin{thebibliography}')
    fim = s.index('\\end{thebibliography}') + len('\\end{thebibliography}')
    itens = re.split(r'\\bibitem\{[^}]*\}', s[ini:fim])[1:]
    linhas = ['\\section*{Referências}']
    for i, item in enumerate(itens, 1):
        texto = item.replace('\\end{thebibliography}', '').replace('\\newblock', '').strip()
        linhas.append(f'[{i}] ' + ' '.join(texto.split()) + '\n')
    return s[:ini] + '\n\n'.join(linhas) + s[fim:]


def larguras_de_tabela(s):
    """Define a largura de cada coluna como fração da linha, proporcional ao conteúdo.

    Sem larguras explícitas o Word e o LibreOffice estreitam as tabelas; com p{f\\linewidth}
    o pandoc grava larguras relativas que ocupam a largura útil da página.
    """
    def visivel(celula):
        t = re.sub(r'\\(multicolumn|cmidrule)\{[^}]*\}(\{[^}]*\})?', '', celula)
        t = re.sub(r'\\(text|mathrm|textbf|textit|emph|code)\b', '', t)
        t = re.sub(r'\\[a-zA-Z]+\*?', 'x', t)  # cada símbolo matemático ocupa ~1 caractere
        n = len(re.sub(r'[{}$^_~\\]', '', t).strip())
        return int(n * 1.4) if '$' in celula else n  # fórmulas ocupam mais espaço que texto

    def ajustar(m):
        spec, corpo = m.group(1), m.group(2)
        colunas = len(re.findall(r'(?<![{\w])[lcr](?![a-z])|p\{[^}]*\}', re.sub(r'@\{\}|>\{[^}]*\}', '', spec)))
        linhas = corpo.replace('\\&', '\x00').split('\\\\')
        tam = [1] * colunas
        for linha in linhas:
            if '\\multicolumn' in linha:
                continue
            for j, celula in enumerate(linha.split('&')[:colunas]):
                tam[j] = max(tam[j], min(visivel(celula), 60))
        # Largura natural em cm para texto de 9 pt (≈0,17 cm por caractere + margens); largura útil 16 cm.
        natural = [0.17 * t + 0.5 for t in tam]
        util = 15.7
        piso = [min(w, 1.5) for w in natural]
        extra = [w - f for w, f in zip(natural, piso)]
        if sum(natural) <= util or sum(extra) == 0 or util <= sum(piso):
            larg = [w * util / sum(natural) for w in natural]
        else:  # colunas curtas mantêm a largura; as longas dividem o espaço restante
            larg = [f + e * (util - sum(piso)) / sum(extra) for f, e in zip(piso, extra)]
        nova = ' '.join(f'p{{{w / 16:.3f}\\linewidth}}' for w in larg)
        return '\\begin{tabular}{' + nova + '}' + corpo + '\\end{tabular}'

    padrao = r'\\begin\{tabular\}\{((?:[^{}]|\{[^{}]*\})*)\}(.*?)\\end\{tabular\}'
    return re.sub(padrao, ajustar, s, flags=re.S)


def virgulas_decimais(s):
    """0{,}25 vira \\text{0,25} dentro de fórmulas (sem espaço após a vírgula no Word) e 0,25 no texto."""
    s = re.sub(r'(?<!\\)\\\$', '\x01', s)  # cifrão literal (US$) não delimita fórmula; \\\\$ sim

    def em_formula(m):
        return re.sub(r'(\d+)\{,\}(\d+)', r'\\text{\1,\2}', m.group(0))
    s = re.sub(r'\$[^$]*\$', em_formula, s)
    s = re.sub(r'(?<!\\)\\\[.*?\\\]', em_formula, s, flags=re.S)  # ignora quebras de linha \\\\[4pt]
    s = re.sub(r'\\begin\{(equation|gather)\}.*?\\end\{\1\}', em_formula, s, flags=re.S)
    return s.replace('{,}', ',').replace('\x01', '\\$')


def preparar():
    s = TEX
    s = re.sub(r'\\cmidrule\([^)]*\)\{[^}]*\}', '', s)
    s = sem_texorpdfstring(s)
    for antigo, novo in [('$^\\dagger$', '†'), ('\\ast', '*'),
                         ('\\langle b|H_C|b\\rangle', '\\langle b\\vert H_C\\vert b\\rangle'),
                         ('|+\\rangle', '\\vert{+}\\rangle'),
                         ('\\boldsymbol\\beta|H_C|\\boldsymbol\\gamma', '\\boldsymbol\\beta\\vert H_C\\vert\\boldsymbol\\gamma'),
                         ('|\\boldsymbol\\gamma,\\boldsymbol\\beta\\rangle', '\\vert\\boldsymbol\\gamma,\\boldsymbol\\beta\\rangle'),
                         ('$\\gamma\\sim U[0,2\\pi)$, $\\beta\\sim U[0,\\pi)$', '$\\gamma\\sim$ U[0, 2$\\pi$), $\\beta\\sim$ U[0, $\\pi$)')]:
        assert antigo in s, antigo
        s = s.replace(antigo, novo)
    s = s.replace('\\Bigl(', '\\left(').replace('\\Bigr)', '\\right)')  # texmath não reconhece \Bigl
    s = figura_pipeline(s)
    s = virgulas_decimais(s)
    s = longtable_para_tabular(s)
    s = re.sub(r'figuras/([\w_]+)\.pdf', r'figuras/\1.png', s)
    s = larguras_de_tabela(s)
    s = legendas_numeradas(s)
    s = equacoes_numeradas(s)
    s = secoes_numeradas(s)
    s = referencias(s)
    s = trocar_comando(s, 'path', lambda a: '\\texttt{' + a.replace('_', '\\_') + '}')
    s = trocar_comando(s, 'paragraph', lambda a: '\\textbf{' + a + '}')
    s = re.sub(r'~?\\ref\{([^}]*)\}', lambda m: '~' + ROTULOS[m.group(1)], s)
    s = re.sub(r'\\label\{[^}]*\}', '', s)
    s = s.replace('\\fbox{\\begin{tabular}', '\\begin{tabular}').replace('\\end{tabular}}\n\\end{center}', '\\end{tabular}\n\\end{center}')
    s = re.sub(r'\\begin\{description\}\[[^\]]*\]', r'\\begin{description}', s)
    s = s.replace('\\multicolumn{8}{@{}l}', '\\multicolumn{8}{l}')
    s = s.replace('\\tableofcontents', '').replace('\\newpage', '').replace('\\appendix', '')
    s = re.sub(r'\\title\{.*?\}\n\\author', '\\\\title{' + TITULO + '}\n\\\\author', s, flags=re.S)
    s = s.replace('\\date{\\today}', '\\date{' + DATA + '}')
    return s


def documento_referencia(destino):
    """Estilos do Word: A4, margens de 2,5 cm, Times New Roman 11 pt e títulos em preto."""
    padrao = subprocess.run(['pandoc', '--print-default-data-file', 'reference.docx'], check=True,
                            capture_output=True).stdout
    with tempfile.TemporaryDirectory() as tmp:
        bruto = Path(tmp) / 'ref.docx'
        bruto.write_bytes(padrao)
        with zipfile.ZipFile(bruto) as z:
            arquivos = {n: z.read(n) for n in z.namelist()}
    estilos = arquivos['word/styles.xml'].decode('utf-8')
    estilos = re.sub(r'<w:rFonts [^>]*/>', '<w:rFonts w:ascii="Times New Roman" w:hAnsi="Times New Roman" '
                     'w:eastAsia="Times New Roman" w:cs="Times New Roman"/>', estilos)
    estilos = re.sub(r'<w:color w:val="[0-9A-Fa-f]{6}"[^>]*/>', '<w:color w:val="000000"/>', estilos)
    estilos = re.sub(r'(<w:docDefaults>.*?<w:sz w:val=")\d+(")', r'\g<1>22\2', estilos, flags=re.S)
    estilos = estilos.replace('</w:styles>', '<w:style w:type="paragraph" w:customStyle="1" w:styleId="TabelaCompacta">'
                              '<w:name w:val="Tabela Compacta"/><w:basedOn w:val="Compact"/><w:qFormat/>'
                              '<w:rPr><w:sz w:val="18"/><w:szCs w:val="18"/></w:rPr></w:style></w:styles>')
    arquivos['word/styles.xml'] = estilos.encode('utf-8')
    doc = arquivos['word/document.xml'].decode('utf-8')
    doc = re.sub(r'<w:pgSz [^>]*/>', '<w:pgSz w:w="11906" w:h="16838"/>', doc)
    doc = re.sub(r'<w:pgMar [^>]*/>', '<w:pgMar w:top="1417" w:right="1417" w:bottom="1417" w:left="1417" '
                 'w:header="708" w:footer="708" w:gutter="0"/>', doc)
    arquivos['word/document.xml'] = doc.encode('utf-8')
    with zipfile.ZipFile(destino, 'w', zipfile.ZIP_DEFLATED) as z:
        for nome, dados in arquivos.items():
            z.writestr(nome, dados)


def celulas_em_9pt(caminho):
    """Usa o estilo TabelaCompacta (9 pt) nas tabelas e ajusta a ordem de elementos ao esquema OOXML."""
    with zipfile.ZipFile(caminho) as z:
        itens = [(i, z.read(i.filename)) for i in z.infolist() if not i.filename.endswith('/')]
    novos = []
    for info, dados in itens:
        if info.filename == 'word/settings.xml':  # ordem exigida pelo esquema: w:zoom logo no início
            xml = dados.decode('utf-8')
            zoom = re.search(r'<w:zoom [^>]*/>', xml)
            if zoom:
                xml = xml.replace(zoom.group(0), '')
                xml = re.sub(r'(<w:settings [^>]*>)', lambda m: m.group(1) + zoom.group(0), xml, count=1)
            dados = xml.encode('utf-8')
        if info.filename == 'word/numbering.xml':  # nsid precisa ter 8 dígitos hexadecimais
            xml = dados.decode('utf-8')
            xml = re.sub(r'<w:nsid w:val="([0-9A-Fa-f]{1,7})"', lambda m: f'<w:nsid w:val="{m.group(1):0>8}"', xml)
            dados = xml.encode('utf-8')
        if info.filename == '[Content_Types].xml' and b'Extension="png"' not in dados:
            dados = dados.replace(b'<Default Extension="xml"', b'<Default Extension="png" ContentType="image/png" /><Default Extension="xml"', 1)
        if info.filename == 'word/document.xml':
            xml = dados.decode('utf-8')
            # Corrige a ordem de elementos que o pandoc grava fora do esquema OOXML.
            xml = re.sub(r'(<m:sty [^>]*/>)(<m:scr [^>]*/>)', r'\2\1', xml)
            xml = re.sub(r'(<m:endChr [^>]*/>)(<m:sepChr [^>]*/>)', r'\2\1', xml)
            xml = re.sub(r'(<w:tblLook [^>]*/>)(<w:jc [^>]*/>)', r'\2\1', xml)
            xml = xml.replace('<m:nor /><m:sty m:val="p" />', '<m:nor />')
            xml = re.sub(r'(<m:mcJc [^>]*/>)(<m:count [^>]*/>)', r'\2\1', xml)
            xml = re.sub(r'<w:tbl>.*?</w:tbl>', lambda m: m.group(0).replace(
                '<w:pStyle w:val="Compact" />', '<w:pStyle w:val="TabelaCompacta" />'), xml, flags=re.S)
            # Sumário sozinho na página 2: quebra de página antes e depois do campo de sumário.
            quebra = '<w:p><w:r><w:br w:type="page" /></w:r></w:p>'
            sumario = re.search(r'<w:sdt>(?:(?!</w:sdt>).)*Table of Contents.*?</w:sdt>', xml, flags=re.S)
            if sumario:
                xml = xml[:sumario.start()] + quebra + sumario.group(0) + quebra + xml[sumario.end():]
            dados = xml.encode('utf-8')
        novos.append((info.filename, dados))
    with zipfile.ZipFile(caminho, 'w', zipfile.ZIP_DEFLATED) as z:
        for nome, dados in novos:
            z.writestr(nome, dados)


def main():
    with tempfile.TemporaryDirectory() as tmp:
        fonte = Path(tmp) / 'relatorio_docx.tex'
        fonte.write_text(preparar(), encoding='utf-8')
        ref = Path(tmp) / 'referencia.docx'
        documento_referencia(ref)
        subprocess.run(['pandoc', str(fonte), '-f', 'latex', '-t', 'docx', '-o', str(SAIDA),
                        '--resource-path', str(AQUI), '--reference-doc', str(ref), '--toc',
                        '-M', 'toc-title=Sumário', '-M', 'lang=pt-BR', '-M', 'abstract-title=Resumo',
                        '-M', f'subtitle={SUBTITULO}'], check=True)
        if __import__('os').environ.get('MANTER_TEX'):
            shutil.copy(fonte, AQUI / 'relatorio_docx.tex')
    celulas_em_9pt(SAIDA)
    print('Gerado', SAIDA)


if __name__ == '__main__':
    main()
