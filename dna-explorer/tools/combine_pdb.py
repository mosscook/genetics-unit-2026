import sys, os
src, out = sys.argv[1], sys.argv[2]
ids = sys.argv[3].split(',')
o = open(out, 'w')
for pid in ids:
    o.write(f'#ENTRY {pid} pdb1\n')
    model = 1
    for line in open(os.path.join(src, pid + '.pdb1')):
        line = line.rstrip('\n')
        if line.startswith('MODEL'):
            try: model = int(line[10:].strip())
            except ValueError: pass
            continue
        if line.startswith('TITLE') or line.startswith('COMPND'):
            o.write('#' + line.rstrip() + '\n'); continue
        if not line.startswith('ATOM  '): continue
        if line[16] not in ' A': continue
        el = line[76:78].strip() if len(line) >= 78 else ''
        if el in ('H', 'D'): continue
        o.write(f'{model} {line[12:54].ljust(42)} {el}\n')
o.close()
