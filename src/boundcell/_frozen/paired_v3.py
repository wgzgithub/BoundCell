"""Exact reference for frozen v3 + user-approved E1; no I/O or RNG.

Read-only v2 parsing/factor/inversion source SHA256:
84603d84d34ba2203ffbfb0343f2ef45d8d156ad3b54d29779649638d8f2e4b0.
"""
from fractions import Fraction as F
import numpy as np
from .paired_v2 import (  # packaging change: import path only
    _donor, _scores, _fraction, _boundary, STRICT_BOUNDARY_REVISION,
    Q, ALPHA, C_MAX, BISECTION_STEPS, capital, invert, _path_row, canonical_bytes,
)

VERSION = 'paired_donor_inference_v3'
ANALYSIS_CONTRACT_SHA256 = '1ebbf2645fa33a8823e8d5e937836a3f60d5b33e1d8495d26aa82766881b9e07'
LEVELS = tuple(F(j,32) for j in range(1,32))


def statistics(control, treated):
    """All frozen levels; arguments are already validated finite arrays."""
    m,n=len(control),len(treated)
    if m==0:
        return [dict(j=j,p_exact=str(p),k=None,threshold=None,
                     X_control_exact=None,X_treated_exact=None,Z_exact='0',
                     empty_override=True) for j,p in enumerate(LEVELS,1)]
    ordered=np.sort(control)
    ks=[min(m,max(1,(j*(m+1)+31)//32)) for j in range(1,32)]
    ts=[float(ordered[k-1]) for k in ks]
    ranks=np.searchsorted(np.sort(treated),ts,side='right') if n else None
    records=[]
    for j,(p,k,t) in enumerate(zip(LEVELS,ks,ts),1):
        x0=F(k,m+1);x1=F(int(ranks[j-1]),n) if n else F(1)
        z=x0-x1 if n else F(0)  # E1 overrides the legacy empty-treated placeholder.
        records.append(dict(j=j,p_exact=str(p),k=k,threshold=t,
            X_control_exact=str(x0),X_treated_exact=str(x1),Z_exact=str(z),empty_override=(n==0)))
    return records


def infer(donors):
    if not isinstance(donors,(list,tuple)) or not donors:
        raise ValueError('A nonempty recruitment-ordered donor list is required')
    seen=set();history=None;evidence=[];records=[];path=[_path_row(0,evidence)]
    for index,raw in enumerate(donors):
        if index:
            selected=max(range(31),key=lambda j:history[j])
            past=history[selected]/index
            c=C_MAX if past>0 else F(0)
        else:selected=None;past=None;c=F(0)
        # The current packet is not opened until the above action is fixed.
        donor_id,control,treated=_donor(raw,seen)
        levels=statistics(control,treated)
        zs=[F(x['Z_exact']) for x in levels]
        row=dict(donor_id=donor_id,n_donors=index+1,n_control_cells=len(control),
            n_treated_cells=len(treated),empty_control=(len(control)==0),
            empty_treated=(len(treated)==0),empty_override=(not len(control) or not len(treated)),
            role='initialization' if index==0 else 'evidence',
            c=float(c),c_exact=str(c),lambda_reference_u='1/5',
            **{'lambda':float(c/(1+Q)),'lambda_exact':str(c/(1+Q))},
            cut_index=selected,level_index=None if selected is None else selected+1,
            p=None if selected is None else float(LEVELS[selected]),
            p_exact=None if selected is None else str(LEVELS[selected]),
            k=None,threshold=None,Z=None,Z_exact=None,X_control_exact=None,
            X_treated_exact=None,past_contrast_exact=None if past is None else str(past),levels=levels)
        if index:
            v=levels[selected];z=zs[selected];evidence.append((z,c))
            row.update(k=v['k'],threshold=v['threshold'],Z=float(z),Z_exact=str(z),
                X_control_exact=v['X_control_exact'],X_treated_exact=v['X_treated_exact'])
            history=[a+b for a,b in zip(history,zs)]
        else:history=zs.copy()
        records.append(row);path.append(_path_row(index+1,evidence))
    final=path[-1]
    return dict(version=VERSION,erratum='E1',analysis_contract_sha256=ANALYSIS_CONTRACT_SHA256,
        strict_boundary_revision=STRICT_BOUNDARY_REVISION,alpha=float(ALPHA),q=float(Q),delta=0.,
        n_donors=len(donors),initialization_donors=1,evidence_donors=len(donors)-1,
        active_bets=sum(c>0 for z,c in evidence),lower_bound=final['lower_bound'],
        log_e_at_q=final['log_e_at_q'],reached_goal=final['reached_goal'],
        grid_kind='fixed_quantile_levels',grid=[float(p) for p in LEVELS],
        level_grid_exact=list(map(str,LEVELS)),path=path,donors=records)
