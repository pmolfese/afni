#!/usr/bin/env python3
"""Public M9a CLI: independent numerical/leakage checks and strict replay guards."""
import argparse
from copy import deepcopy
import hashlib
import json
from pathlib import Path
import subprocess
import gzip
import shlex
import tempfile
import numpy as np
from test_cli import write_matrix, run
from test_cca_heldout import fixture
from test_cca_ridge import plans_for
from test_cca_ridge_nested import Audit, GRID, leakage, boundaries
import cca_ridge_reference as ref

class CLI(Audit):
    def __init__(self, driver, root):
        super().__init__(driver, root)
        self.serial = self.replays = 0

    def prepare(self, x, y, z, plan, grid=GRID, px=0, py=0, modes=2,
                subjects=None, sources=None, inner=None):
        """Write real images/tables and the public parent/grid file."""
        n, p = x.shape; q = y.shape[1]; nz = 0 if z is None else z.shape[1]
        nx = 4*((p+23)//24); width = nx*6
        full = np.zeros((n, width), np.float32); full[:, :p] = x
        write_matrix(self.root/'input.nii', full, shape=(nx, 3, 2))
        write_matrix(self.root/'mask.nii', np.array([[1]*p+[0]*(width-p)], np.int16), shape=(nx, 3, 2))
        alias = self.root/'alias.nii'
        if not alias.exists(): alias.symlink_to(self.root/'input.nii')
        subjects = plan.units if subjects is None else subjects
        sources = [f'{self.root}/input.nii[{i}]' for i in range(n)] if sources is None else sources
        header = ['ID', 'Subj', 'Unit', 'Fold']+[f'y{j}' for j in range(q)]+[f'z{j}' for j in range(nz)]+['InputFile']
        lines = [' '.join(header)]
        for i in range(n):
            values = list(np.asarray(y[i], np.float32)) + ([] if z is None else list(np.asarray(z[i], np.float32)))
            lines.append(' '.join([plan.row_ids[i], subjects[i], plan.units[i], plan.assignments[i]]+
                                  [format(float(v), '.9g') for v in values]+[sources[i]]))
        (self.root/'table.txt').write_text('\n'.join(lines)+'\n')
        if inner is None:
            splits = ref.splits(plan)
            inner = [(name, [plan.row_ids[i] for i in splits[f][0].train], list(assign), list(levels))
                     for f, (name, assign, levels) in enumerate(plan.inner)]
        lines = ['3dCCA_RIDGE_PLAN 1', f'{len(inner)} {len(grid)}', ' '.join(format(v, '.17g') for pair in grid for v in pair)]
        for name, ids, assignments, levels in inner:
            lines += [f'{name} {len(ids)} {len(levels)}', ' '.join(levels)]
            lines += [f'{row} {fold}' for row, fold in zip(ids, assignments)]
        (self.root/'inner.txt').write_text('\n'.join(lines)+'\n')

        args = ['-dataTableFile', self.root/'table.txt', '-mask', self.root/'mask.nii',
                '-behav', ','.join(f'y{j}' for j in range(q)), '-row_id', 'ID',
                '-eval_unit', 'Unit', '-eval_fold', 'Fold', '-eval_modes', str(modes),
                '-ridge_plan', self.root/'inner.txt']
        args += ['-eval_fixed'] if plan.fixed else ['-eval_order', ','.join(plan.order)]
        if nz: args += ['-nuisance', ','.join(f'z{j}' for j in range(nz))]
        if px: args += ['-cca_pca_x', str(px)]
        if py: args += ['-cca_pca_y', str(py)]
        return args

    def command(self, args, good=True):
        """A rejected command must leave no output; positive output is JSON only."""
        self.calls += 1; self.serial += 1
        prefix = self.root/f'run{self.serial}'
        run(self.driver, [*args, '-prefix', str(prefix)+'.nii.gz'], good=good)
        outputs = list(self.root.glob(prefix.name+'.*'))
        if not good:
            self.negatives += 1
            assert not outputs, outputs
            return None
        self.output = prefix.with_suffix('.cca_ridge.json')
        assert outputs == [self.output], outputs
        result = json.loads(self.output.read_text())
        assert result['format'] == '3dCCA_RIDGE_NESTED' and result['version'] == 1
        assert result['protocol'] == ref.PROTOCOL['protocol']
        return result

    def replay(self, args, record):
        self.command([*args, '-ridge_load', record])
        assert self.output.read_bytes() == record.read_bytes()
        self.output.unlink(); self.replays += 1

    def invoke(self, x, y, z, plan, grid=GRID, px=0, py=0, modes=2,
               action='none', good=True, subjects=None, sources=None, inner=None):
        assert action == 'none'
        args = self.prepare(x, y, z, plan, grid, px, py, modes, subjects, sources, inner)
        result = self.command(args, good)
        if good:
            record = self.output
            self.replay(args, record)
            record.unlink()
        return result


def leaf_spans(text):
    """Locate one representative leaf per array and every object field in the
    original canonical JSON; mutate only that token, preserving all other bytes."""
    decoder=json.JSONDecoder()
    def walk(pos, report=True):
        if text[pos] in '[{':
            kind=text[pos];pos+=1;first=True
            while text[pos] not in ']}':
                if not first: assert text[pos]==',';pos+=1
                if kind=='{':
                    _,pos=decoder.raw_decode(text,pos);assert text[pos]==':';pos+=1
                pos=yield from walk(pos,report and (kind=='{' or first))
                first=False
            return pos+1
        value,end=decoder.raw_decode(text,pos)
        if report: yield pos,end,value
        return end
    yield from walk(0)


def help_examples(a):
    """Execute the three commands and full text tables actually printed by help."""
    helptext=subprocess.check_output([a.driver,'-help'],text=True)
    text=helptext[helptext.index('6a. Single prespecified'):]
    def table(name, start, stop):
        block=text.split(start,1)[1].split(stop,1)[0]
        (a.root/name).write_text('\n'.join(line.strip() for line in block.strip().splitlines())+'\n')
    table('ridge_table.txt','Create ridge_table.txt (each image is a subject map on the same grid):\n','Create ridge_one.txt:')
    table('ridge_one.txt','Create ridge_one.txt:\n','Run:')
    table('ridge_grid.txt','same parent rows:\n','Run:')
    rng=np.random.default_rng(9087)
    def image(name, data):
        path=a.root/'scratch.nii';write_matrix(path,data)
        with gzip.open(a.root/name,'wb') as fp:fp.write(path.read_bytes())
    image('group_mask.nii.gz',np.array([[1,1,1]+[0]*21],np.int16))
    for i in range(1,13):image(f's{i:02}.nii.gz',rng.normal(size=(1,24)))
    commands=[];active=[]
    for line in text.splitlines():
        if line.startswith('  3dCCA ') or active:
            active.append(line.strip().removesuffix('\\').strip())
            if not line.endswith('\\'):
                commands.append(shlex.split(' '.join(active)));active=[]
    assert len(commands)==3
    for command in commands:
        proc=subprocess.run([str(a.driver),*command[1:]],cwd=a.root,capture_output=True,text=True)
        assert proc.returncode==0,proc.stderr
    tuned=a.root/'ridge_tuned.cca_ridge.json'
    assert tuned.read_bytes()==(a.root/'ridge_verified.cca_ridge.json').read_bytes()
    for name in ('ridge_one','ridge_tuned'):
        result=json.loads((a.root/(name+'.cca_ridge.json')).read_text())
        assert result['parents'][0]['outer']['status']==0
        assert result['count']==[1]
    print('PASS all three embedded help examples with written tables/plans and strict replay',flush=True)

def guards(a, plan):
    """CLI guards, strict EOF, full model/input/plan tampering and cross-scope replay."""
    x, y, z, *_ = fixture()
    args = a.prepare(x, y, z, plan)
    a.command(args); record = a.output; original = record.read_bytes()
    for extra in (['-eval_load', record], ['-permute_exact'], ['-cluster', 'Unit'],
                  ['-ridge_plan', a.root/'inner.txt'], ['-method', 'rcca'],
                  ['-ridge_load', a.root/'missing.json']):
        a.command([*args, *extra], False)
    for option in ('-ridge_plan', '-row_id', '-eval_unit', '-eval_modes', '-eval_order'):
        short = args.copy(); i = short.index(option); del short[i:i+2]
        a.command([*short, '-ridge_load', record], False)
    # Every serialized field is bound, including failure records, raw scores,
    # grid order, parent-local rows, units, geometry and computed selection.
    mutations = 0
    text=original.decode()
    for lo,hi,old in leaf_spans(text):
        changed='altered' if isinstance(old,str) or old is None else old+1
        record.write_text(text[:lo]+json.dumps(changed)+text[hi:])
        a.command([*args, '-ridge_load', record], False); mutations += 1
    for changed in (original[:-1], original+b' ', original+b'{}', b'',
                    original.replace(b'"version":1', b'"version":2', 1),
                    original.replace(b'"selected":', b'"selecteD":', 1)):
        record.write_bytes(changed); a.command([*args, '-ridge_load', record], False)
    record.write_bytes(original)
    # Change actual current inputs/control order while preserving saved evidence.
    for control, val in (('-eval_modes','1'), ('-cca_pca_x','1'), ('-rank_tol','1e-8'),
                         ('-behav','y1,y0,y2'), ('-eval_order',','.join(plan.order[::-1]))):
        changed=args.copy()
        if control in changed: changed[changed.index(control)+1]=val
        else: changed += [control,val]
        a.command([*changed,'-ridge_load',record],False)
    for block in ('x','y','z'):
        xx,yy,zz=x.copy(),y.copy(),z.copy();dict(x=xx,y=yy,z=zz)[block][0,0]+=1
        changed=a.prepare(xx,yy,zz,plan);a.command([*changed,'-ridge_load',record],False)
    args=a.prepare(x,y,z,plan)
    planfile=a.root/'inner.txt'; raw=planfile.read_text()
    for bad in ('', raw+'junk', raw.replace('3dCCA_RIDGE_PLAN 1','3dCCA_RIDGE_PLAN 2'),
                raw.replace('3dCCA_RIDGE_PLAN','wrong'), raw.replace('4 5','4x 5',1),
                raw.replace('4 5','129 5',1), raw.replace('4 5','4 129',1),
                raw.replace('4 5','4 -1',1), raw[:len(raw)//2], 'x'*256, raw.replace('3dCCA_RIDGE_PLAN','3dCCA_RIDGE_PLAN\0hidden')):
        planfile.write_text(bad);a.command(args,False)
    planfile.write_text(raw)
    # A valid plan change must also reject an existing record.
    for grid in (GRID[::-1], [(2., 3.)]):
        changed=a.prepare(x,y,z,plan,grid);a.command([*changed,'-ridge_load',record],False)
    for grid in ([], [(-1.,1.)], [(np.nan,1.)], [(np.inf,1.)], [(1.,1.),(1.,1.)]):
        a.invoke(x,y,z,plan,grid,good=False)
    splits=ref.splits(plan)
    rawinner=[(name,[plan.row_ids[i] for i in splits[f][0].train],list(assign),list(levels))
              for f,(name,assign,levels) in enumerate(plan.inner)]
    for change in ('name','row','reorder','duplicate','missing','split','empty','levels','unknown','parent-order'):
        inner=deepcopy(rawinner);name,ids,assign,levels=inner[0]
        if change=='name':inner[0]=('unknown',ids,assign,levels)
        if change=='row':ids[0]=plan.row_ids[splits[0][0].test[0]]
        if change=='reorder':ids[0],ids[1]=ids[1],ids[0]
        if change=='duplicate':ids[1]=ids[0]
        if change=='missing':ids.pop();assign.pop()
        if change=='split':assign[0]=levels[1]
        if change=='empty':levels.append('empty')
        if change=='levels':levels[1]=levels[0]
        if change=='unknown':assign[0]='unknown'
        if change=='parent-order':inner.reverse()
        a.invoke(x,y,z,plan,inner=inner,good=False)
    args=a.prepare(x,y,z,plan)
    c2args=args.copy();i=c2args.index('-ridge_plan');del c2args[i:i+2]
    prefix=a.root/'classical'
    run(a.driver,[*c2args,'-prefix',prefix])
    classical=prefix.with_suffix('.cca_eval.json')
    a.command([*args,'-ridge_load',classical],False)
    run(a.driver,[*c2args,'-eval_load',record,'-prefix',a.root/'badclassical'],good=False)
    assert not list(a.root.glob('badclassical.*'))
    # Normalized source aliases remain valid and preserve exact replay.
    aliases=[f'{a.root}/alias.nii[{i}]' for i in range(len(x))]
    args=a.prepare(x,y,z,plan,sources=aliases);a.replay(args,record)
    print(f'PASS {a.negatives} CLI/replay negatives, including {mutations} serialized field mutations',flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--bin',type=Path,required=True);p.add_argument('--report',type=Path)
    args=p.parse_args()
    with tempfile.TemporaryDirectory(prefix='cca-m9a-cli-') as folder:
        a=CLI(args.bin.resolve(strict=True),Path(folder))
        plan=leakage(a);boundaries(a,plan);guards(a,plan);help_examples(a)
        report=dict(binary=str(a.driver),sha256=hashlib.sha256(a.driver.read_bytes()).hexdigest(),
                    calls=a.calls,replays=a.replays,negative_cases=a.negatives,
                    reference_comparisons=a.comparisons,model_comparisons=a.models,
                    outer_poisons=40,inner_poisons=150,maximum_error=a.maximum,
                    protocol_sha256=ref.PROTOCOL_SHA256)
        if args.report:args.report.write_text(json.dumps(report,indent=2)+'\n')
        print(json.dumps(report,indent=2))
if __name__=='__main__': main()
