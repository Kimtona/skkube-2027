"""WT-only analysis of official C04 Boltz PDB outputs; no design or scoring.

Use direct OPM -> antigen rigid fits with explicit verified offsets. The
projected gap is a local geometric proxy, not a membrane distance measurement.
All model ranks are evaluated. Raw model files need not enter the repository.
"""
import argparse
import csv
import json
from pathlib import Path
import numpy as np
from .evaluate import sha256
from .geometry import measure, rigid_fit
from .reference_audit import read_opm_surface, mapped_pairs, pick_ca
from .structures import load_atoms

AA = dict(zip('ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU MET ASN PRO GLN ARG SER THR VAL TRP TYR'.split(), 'ACDEFGHIKLMNPQRSTVWY'))


def fasta(path):
    records = {}; key = None
    for line in Path(path).read_text().splitlines():
        if line.startswith('>'):
            key = line[1:].split('|')[0]
            if key in records: raise ValueError('Duplicate FASTA ID')
            records[key] = ''
        elif line.strip():
            records[key] += line.strip()
    return records


def verify_model(atoms, sequences):
    if {a.chain for a in atoms.values()} != set(sequences):
        raise ValueError('Unexpected model chain IDs')
    for chain, seq in sequences.items():
        ca = pick_ca(atoms, chain)
        if [a.residue for a in ca] != list(range(1, len(seq)+1)) or any(a.insertion for a in ca):
            raise ValueError(f'Noncanonical numbering / missing CA: {chain}')
        if ''.join(AA[a.residue_name] for a in ca) != seq:
            raise ValueError(f'Sequence mismatch: {chain}')


def fit_pairs(pairs, plane):
    fit = rigid_fit([s.xyz for s,t in pairs], [t.xyz for s,t in pairs])
    return fit, plane.transformed(fit)


def atom_position(atoms, chain, residue):
    return atoms[(chain,residue,'','CA')].xyz


def ca_confidence(path):
    out = {}
    for line in Path(path).read_text().splitlines():
        if line.startswith('ATOM  ') and line[12:16].strip() == 'CA':
            out[(line[21:22].strip(), int(line[22:26]))] = float(line[60:66])
    return out


def heavy_contacts(a, b, cutoff=4.5):
    """Return residue pairs at <= cutoff between protein heavy atoms."""
    a = [x for x in a if not x.name.lstrip('0123456789').startswith(('H','D'))]
    b = [x for x in b if not x.name.lstrip('0123456789').startswith(('H','D'))]
    if not a or not b: raise ValueError('Empty interface side')
    # Bounded broadcast, no additional dependencies.
    by = np.array([x.xyz for x in b]); hits = set()
    for i in range(0,len(a),128):
        sub = a[i:i+128]; ax = np.array([x.xyz for x in sub])
        ix,iy = np.where(np.sum((ax[:,None,:]-by[None,:,:])**2,axis=2) <= cutoff**2)
        hits.update(((sub[k].chain,sub[k].residue),(b[j].chain,b[j].residue)) for k,j in zip(ix,iy))
    return hits


def interface_footprint(atoms, ref, which):
    # B43 and OKT3 footprints in the provided experimental complexes;
    # OKT3 is a proxy for L2K, not the identical WT binder.
    if which == 'CD19':
        lo,hi = 1,250
        model_ant = lambda a:a.chain=='B'
        ref_ant = lambda a:a.chain=='A' and 21<=a.residue<=277
        numbering = lambda a:('B',a.residue-20)
    else:
        lo,hi = 256,498
        model_ant = lambda a:a.chain in 'CD'
        ref_ant = lambda a:a.chain=='A' and (1<=a.residue<=81 or 108<=a.residue<=203)
        numbering = lambda a:('D',a.residue) if a.residue<=81 else ('C',a.residue-107)
    r_ant = [a for a in ref.values() if ref_ant(a)]
    p_ant = [a for a in atoms.values() if model_ant(a)]
    r_contacts = heavy_contacts(r_ant,[a for a in ref.values() if a.chain in ('H','L')])
    p_contacts = heavy_contacts(p_ant,[a for a in atoms.values() if a.chain=='A' and lo<=a.residue<=hi])
    def ref_to_model(key):
        return (('B',key[1]-20) if which=='CD19' else ('D',key[1]) if key[1]<=81 else ('C',key[1]-107))
    observed = {numbering(a) for a in r_ant if a.name=='CA'}
    ref_ep = {ref_to_model(a) for a,b in r_contacts}
    pred_ep_all = {a for a,b in p_contacts}
    pred_ep = pred_ep_all & observed
    overlap = ref_ep & pred_ep
    return {'reference_contact_residues':len(ref_ep),'predicted_contact_residues_all':len(pred_ep_all),
            'predicted_contact_residues_comparable':len(pred_ep),'overlap':len(overlap),
            'reference_recall':len(overlap)/len(ref_ep) if ref_ep else None,
            'predicted_precision_observed':len(overlap)/len(pred_ep) if pred_ep else None,
            'jaccard':len(overlap)/len(ref_ep|pred_ep) if ref_ep|pred_ep else None,
            'contact_residue_pairs':len(p_contacts), 'reference_epitope':sorted(ref_ep),
            'predicted_epitope':sorted(pred_ep_all)}


def surface_diagnostic(atoms, plane):
    rows = {}
    for chain in sorted({a.chain for a in atoms.values()}):
        ca = pick_ca(atoms, chain)
        h = np.array([plane.signed_height(a.xyz) for a in ca]);
        rows[chain] = {'min_ca_height_A':float(h.min()), 'negative_ca':int((h<0).sum()),
                       'ca_below_minus_5_A':int((h< -5).sum()),'negative_residues':[a.residue for a,v in zip(ca,h) if v<0]}
    return rows


def evaluate_one(path, sequences, b_ref,t_ref,b_plane,t_plane,b_bound,t_bound):
    atoms = load_atoms(path); verify_model(atoms,sequences)
    b,bmap = mapped_pairs(b_ref,atoms,'B',1,257,'A',20)
    c,cmap = mapped_pairs(t_ref,atoms,'C',1,96,'f',22)
    d,dmap = mapped_pairs(t_ref,atoms,'D',1,81,'g',22)
    conf=ca_confidence(path)
    # At 274 the CD19 CA lies very close to the carbonyl boundary; use the
    # near-boundary TCR gamma112 and epsilon128 CA midpoint for the local site.
    # These are reference site proxies, not observed cell membrane anchors.
    ba=atom_position(b_ref,'A',274); gamma=atom_position(t_ref,'g',112); eps=atom_position(t_ref,'f',128)
    ta=(gamma+eps)/2
    scenarios={}
    for min_conf in (None,70,90):
        bp=b if min_conf is None else [(s,p) for s,p in b if conf[(p.chain,p.residue)]>=min_conf]
        tp=c+d if min_conf is None else [(s,p) for s,p in c+d if conf[(p.chain,p.residue)]>=min_conf]
        bf,bp_plane=fit_pairs(bp,b_plane);tf,tp_plane=fit_pairs(tp,t_plane)
        g=measure(bp_plane,tp_plane,bf.point(ba),tf.point(ta))
        g.update({'CD19_fit_rmsd_A':bf.rmsd,'CD3_fit_rmsd_A':tf.rmsd,'CD19_n':len(bp),'CD3_n':len(tp)})
        if min_conf is None:
            g['anchor_sensitivity']={name:measure(bp_plane,tp_plane,bf.point(banchor),tf.point(tanchor)) for name,banchor,tanchor in [
                ('CD19_A292',atom_position(b_ref,'A',292),ta),('CD3_gamma112',ba,gamma),('CD3_epsilon128',ba,eps)]}
            g['b_plane']={'point':bp_plane.point.tolist(),'normal':bp_plane.normal.tolist()}
            g['t_plane']={'point':tp_plane.point.tolist(),'normal':tp_plane.normal.tolist()}
            g['b_half_space']=surface_diagnostic(atoms,bp_plane);g['t_half_space']=surface_diagnostic(atoms,tp_plane)
        scenarios['all_CA' if min_conf is None else f'pLDDT_ge_{min_conf}']=g
    return {'file':path.name, 'sha256':sha256(path),'mappings':[bmap,cmap,dmap],
            'geometry':scenarios,'CD19_footprint':interface_footprint(atoms,b_bound,'CD19'),
            'CD3_footprint':interface_footprint(atoms,t_bound,'CD3'),
            'central_linker_mean_plddt':float(np.mean([conf[('A',i)] for i in range(251,256)]))}


def pae_blocks(path):
    with np.load(path, allow_pickle=False) as data:
        matrix = data['pae']
    if matrix.shape != (932,932) or not np.isfinite(matrix).all() or (matrix<0).any():
        raise ValueError('Unexpected WT PAE array')
    # Full residue-block means, including non-interface residues. Both
    # orientations are retained; these are not pairwise binding energies.
    blocks = {'CD19arm_CD19':(slice(0,250),slice(498,755)),
              'CD3arm_CD3epsilon':(slice(255,498),slice(755,851)),
              'arm1_arm2':(slice(0,250),slice(255,498)),
              'CD19_CD3epsilon':(slice(498,755),slice(755,851))}
    return {name:{'row_first_col_second_mean_A':float(matrix[a,b].mean()),
                  'row_second_col_first_mean_A':float(matrix[b,a].mean())} for name,(a,b) in blocks.items()}


def run(results, reference, dataset):
    seq=fasta(dataset/'target_antigens.fasta'); seq_a=fasta(dataset/'blinatumomab_core_498aa.fasta')['Blinatumomab_Core_498aa']
    seqs={'A':seq_a,'B':seq['CD19_ECD_WT'],'C':seq['CD3E_ECD'],'D':seq['CD3G_ECD']}
    if list(map(len,seqs.values())) != [498,257,96,81] or seq_a[250:255]!='GGGGS': raise ValueError('Unexpected official sequence')
    bp=reference/'7jic.opm.pdb';tp=reference/'6jxr.opm.pdb';bb=dataset/'cd19_b43fv_6AL5_clean.pdb';tb=dataset/'cd3eg_okt3fv_1SY6_clean.pdb'
    bplane,_=read_opm_surface(bp);tplane,_=read_opm_surface(tp); br,tr,bbound,tbound=map(load_atoms,(bp,tp,bb,tb))
    with (results/'cofolding_summary.csv').open() as f: ranks=list(csv.DictReader(f))
    with (results/'interface_scores.csv').open() as f: interfaces=list(csv.DictReader(f))
    if sorted(int(r['rank']) for r in ranks)!=[1,2,3,4,5] or len({r['structure_file'] for r in ranks})!=5: raise ValueError('All five distinct WT sample ranks required')
    out=[]
    for r in sorted(ranks,key=lambda x:int(x['rank'])):
        path=results/r['structure_file']; m=evaluate_one(path,seqs,br,tr,bplane,tplane,bbound,tbound)
        m['rank']=int(r['rank']);m['summary']=r;m['pae_block_means']=pae_blocks(results/r['pae_file']);m['interface_scores']=[x for x in interfaces if x['structure_file']==path.name]
        out.append(m)
    return {'scope':'WT only: conditional OPM carbonyl plane proxy; no direct membrane observation or functional prediction.',
        'provenance_sha256':{str(x.relative_to(results)):sha256(x) for x in (results/'cofolding_summary.csv',results/'interface_scores.csv',*(results/r['pae_file'] for r in ranks))},
        'reference_sha256':{x.name:sha256(x) for x in (bp,tp,bb,tb,dataset/'target_antigens.fasta',dataset/'blinatumomab_core_498aa.fasta')},'samples':out}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('results','reference','dataset','output'): p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args(); report=run(a.results,a.reference,a.dataset)
    with a.output.open('x') as f: json.dump(report,f,indent=2,allow_nan=False);f.write('\n')

if __name__=='__main__': main()
