"""Exact ordering of binary64 sums at strict response boundaries.

No response threshold or probability is rounded, shifted or regularized here.
Candidate origins avoid (x+d)-d round trips. Correctly rounded sums can only
misclassify a finite support equal to the rounded query; error-free TwoSum
resolves that tie. Exceptional intermediate overflow uses exact Fraction.
"""
from fractions import Fraction
import numpy as np

NUMERICAL_REVISION = 'STRICT_BINARY64_V1'
_COUNTS = dict(search_queries=0,rounded_atom_ties=0,fraction_fallbacks=0,overflow_queries=0)

def boundary_diagnostics(reset=False):
    result=dict(_COUNTS)
    if reset:
        for k in _COUNTS:_COUNTS[k]=0
    return result

def _error_sign(a,b,s):
    """Sign of exact(a+b)-s for finite correctly rounded s."""
    a,b,s=np.broadcast_arrays(np.asarray(a,float),np.asarray(b,float),np.asarray(s,float))
    with np.errstate(over='ignore',invalid='ignore',under='ignore'):
        bv=s-a;av=s-bv;br=b-bv;ar=a-av;e=ar+br
    good=np.isfinite(bv)&np.isfinite(av)&np.isfinite(br)&np.isfinite(ar)&np.isfinite(e)
    sign=np.sign(np.where(good,e,0)).astype(np.int8)
    for i in np.flatnonzero(~good):
        exact=Fraction(float(a.flat[i]))+Fraction(float(b.flat[i]))-Fraction(float(s.flat[i]))
        sign.flat[i]=(exact>0)-(exact<0);_COUNTS['fraction_fallbacks']+=1
    return sign

def exact_searchsorted(support,a,b=0.,*,side='right'):
    """Count sorted support entries < or <= the exact binary64 sum a+b."""
    if side not in ['left','right']:raise ValueError('side must be left/right')
    support=np.asarray(support,float);a,b=np.broadcast_arrays(np.asarray(a,float),np.asarray(b,float))
    if not np.isfinite(a).all() or not np.isfinite(b).all():raise ValueError('finite sum operands required')
    if support.ndim!=1 or not len(support) or not np.isfinite(support).all():raise ValueError('finite nonempty sorted support required')
    with np.errstate(over='ignore',under='ignore',invalid='ignore'):q=a+b
    left=np.searchsorted(support,q,side='left');right=np.searchsorted(support,q,side='right')
    ties=(left!=right)&np.isfinite(q)
    _COUNTS['search_queries']+=q.size;_COUNTS['rounded_atom_ties']+=int(ties.sum());_COUNTS['overflow_queries']+=int((~np.isfinite(q)).sum())
    answer=np.array(left if side=='left' else right,copy=True)
    if np.any(ties):
        sign=_error_sign(a[ties],b[ties],q[ties])
        answer[ties]=np.where(sign>0,right[ties],left[ties]) if side=='left' else np.where(sign<0,left[ties],right[ties])
    return answer

def strict_candidate_ranks(control,treated,delta):
    """F0-right,F0-left,F1-right ranks at both exact breakpoint origins.

    The concatenation need not be sorted or deduplicated: all downstream
    operations are extrema of pointwise constraints, never interpolation.
    """
    a=np.asarray(control,float);b=np.asarray(treated,float);d=float(delta)
    if not np.isfinite(d):raise ValueError('finite delta required')
    i0r=np.r_[exact_searchsorted(a,b,-d,side='right'),np.searchsorted(a,a,side='right')]
    i0l=np.r_[exact_searchsorted(a,b,-d,side='left'),np.searchsorted(a,a,side='left')]
    i1=np.r_[np.searchsorted(b,b,side='right'),exact_searchsorted(b,a,d,side='right')]
    return i0r,i0l,i1

def at_ranks(values,ranks,left_value=0.):
    values=np.asarray(values)
    prefix=np.full(values.shape[:-1]+(1,),left_value,dtype=values.dtype)
    return np.take(np.concatenate([prefix,values],axis=-1),ranks,axis=-1)

def strict_difference_gt(y1,y0,delta):
    """Exact real y1-y0>delta on finite binary64 inputs; broadcast compatible."""
    a,b,d=np.broadcast_arrays(np.asarray(y1,float),-np.asarray(y0,float),np.asarray(delta,float))
    if not (np.isfinite(a).all() and np.isfinite(b).all() and np.isfinite(d).all()):raise ValueError('finite strict-event inputs required')
    with np.errstate(over='ignore',under='ignore',invalid='ignore'):s=a+b
    result=np.array(s>d,copy=True);ties=s==d
    if np.any(ties):result[ties]=_error_sign(a[ties],b[ties],s[ties])>0
    return result
