import numpy as np
from common import *
GM=1.00134*0.01720209895**2; C=173.1446327; EP=2459900.0
def prop(r,v,dt):
    """two-body f,g series about barycentre (dt << period)"""
    dt=np.asarray(dt)[...,None]; r0=np.sqrt(r@r); u=GM/r0**3; p=r@v/r0**2; q=v@v/r0**2-u
    f=1-u*dt**2/2+u*p*dt**3/2+(3*u*q-15*u*p*p+u*u)*dt**4/24; g=dt-u*dt**3/6+u*p*dt**4/4
    return f*r+g*v
def state(p):   # ra,dec(deg) at EP barycentric, dist au, mu_ra*cosd, mu_dec ("/day), rdot au/day
    a,d=np.radians(p[0]),np.radians(p[1]); n=unit(p[0],p[1]); e=np.array([-np.sin(a),np.cos(a),0]); k=np.array([-np.sin(d)*np.cos(a),-np.sin(d)*np.sin(a),np.cos(d)])
    return n*p[2],p[2]*(p[3]*e+p[4]*k)/206264.806+p[5]*n
def topo(p,t,xb):
    r,v=state(p); X=prop(r,v,t-EP)-xb
    for _ in range(2): X=prop(r,v,t-np.sqrt((X**2).sum(-1))/C-EP)-xb
    return X
def elements(p):
    r,v=state(p); ob=np.radians(23.4392911); Rm=np.array([[1,0,0],[0,np.cos(ob),np.sin(ob)],[0,-np.sin(ob),np.cos(ob)]]); r=Rm@r;v=Rm@v
    R=np.linalg.norm(r); a=1/(2/R-v@v/GM); h=np.cross(r,v); ev=np.cross(v,h)/GM-r/R; e=np.linalg.norm(ev); i=np.degrees(np.arccos(h[2]/np.linalg.norm(h)))
    n=np.array([-h[1],h[0],0]); O=np.degrees(np.arctan2(n[1],n[0]))%360; w=np.degrees(np.arctan2(np.cross(n,ev)@h/np.linalg.norm(h),n@ev))%360
    f=np.degrees(np.arctan2(np.cross(ev,r)@h/np.linalg.norm(h),ev@r))
    E=2*np.arctan(np.sqrt(max(0,(1-e)/(1+e)))*np.tan(np.radians(f)/2)) if e<1 else np.nan; Ma=np.degrees(E-e*np.sin(E))
    return a,e,i,O,w,Ma,a*(1-e),R
