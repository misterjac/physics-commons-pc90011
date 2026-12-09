"""Simulate four-qubit Haar circuits directly, retaining fixed gates across all records."""
from itertools import product
import numpy as np

rng=np.random.default_rng(90011)
I=np.eye(2)
paulis=[I,np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1,-1])]
dim=16
pauli_basis=np.stack([np.kron(np.kron(paulis[a],paulis[b]),np.kron(paulis[c],paulis[d]))
                      for a,b,c,d in product(range(4),repeat=4)])
initial=np.diag([1.]+[0.]*(dim-1))
indices=np.arange(dim)


def haar():
    z=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4))
    q,r=np.linalg.qr(z)
    phase=np.diag(r)
    return q*(phase/abs(phase))[None,:]


def unitary():
    return np.kron(I,np.kron(haar(),I))@np.kron(haar(),haar())


def groups(mask):
    return indices&mask


def dephase(rho,labels):
    return np.where(labels[:,None]==labels[None,:],rho,0)


purities=[]
separable_checks=0
for trial in range(1600):
    rho=initial
    for _ in range(4):
        U=unitary()
        labels=groups(int(rng.integers(16)))
        rho=dephase(U@rho@U.conj().T,labels)
    purities.append(dim*np.vdot(rho,rho).real-1)
    if trial<100:
        r=np.einsum('pij,ji->p',pauli_basis,rho).real
        S=sum(abs(r[1:]))
        if S<=1:
            mixture=(1-S)*np.eye(dim)
            for coeff,P in zip(r[1:],pauli_basis[1:]):
                mixture=mixture+abs(coeff)*(np.eye(dim)+np.sign(coeff)*P)
            assert np.max(abs(mixture/dim-rho))<1e-12
            separable_checks+=1
mean=np.mean(purities); se=np.std(purities,ddof=1)/np.sqrt(len(purities))
assert abs(mean-.2191887303)<6*se
assert separable_checks>0
print(f'Four-qubit Haar mean excess purity: {mean:.6f}, standard error {se:.6f}')
print(f'{separable_checks} fixed-circuit outputs passed the explicit separable-mixture reconstruction')

# A fixed mask with one singly measured middle pair followed by a doubly measured pair.
moments=[]
for _ in range(500):
    states=[initial.copy()]; rho=initial
    for mask in (4,6):
        U=unitary()
        labels=groups(mask)
        rho=dephase(U@rho@U.conj().T,labels)
        children=[]
        for state in states:
            state=U@state@U.conj().T
            for v in np.unique(labels):
                projector=labels==v
                children.append(state*projector[:,None]*projector[None,:])
        states=children
    assert np.max(abs(sum(states)-rho))<2e-13
    prob=np.array([np.trace(s).real for s in states])
    assert abs(sum(prob)-1)<1e-12
    moments.append([sum(prob**s) for s in (2,4)])
measured=np.mean(moments,axis=0)
for i,s in enumerate((2,4)):
    bound=12/((s+2)*(s+3))*24/((s+1)*(s+2)*(s+3))
    assert measured[i]<bound
    print(f'Fixed-mask mean Z_{s}: {measured[i]:.6f}, analytic upper bound {bound:.6f}')
