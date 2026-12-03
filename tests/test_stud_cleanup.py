import networkx as nx
import numpy as np
import pytest

from VesselEMPy.stud_cleanup import prune_studs_direct
from VesselEMPy.thinning import prune_stubs


def bent_stud():
    points=np.array([[0,0,0],[0,4,0],[0,4,4],[0,0,1],[0,0,-100],[0,0,100]],float)
    g=nx.Graph()
    g.add_nodes_from((i,dict(nm=p)) for i,p in enumerate(points))
    g.add_edges_from((a,b,dict(length=float(np.linalg.norm(points[a]-points[b]))))
                     for a,b in [(0,1),(1,2),(2,3),(0,4),(0,5)])
    return g,np.ones(len(points)),np.zeros((1,1,1),np.uint8)


def test_chord_removes_bent_terminal_while_existing_arc_rule_keeps_it():
    g,r,m=bent_stud();old=g.copy()
    assert prune_stubs(old,r,2,m,[1,1,1],set())==0
    events=[];out=prune_studs_direct(g,r,2,m,[1,1,1],emit=events.append)
    assert out['removed_studs']==1 and out['removed_nodes']==3
    assert set(g)=={0,4,5} and set(g.edges)=={(0,4),(0,5)}
    edit=next(x for x in events if x['event']=='removed_stud')
    assert edit['chord_nm']==1 and edit['arc_nm']>edit['threshold_nm']


def test_protected_endpoint_and_disabled_factor_are_preserved():
    for factor,protected in [(2,{3}),(0,set())]:
        g,r,m=bent_stud();before=set(g.edges)
        assert prune_studs_direct(g,r,factor,m,[1,1,1],protected)['removed_studs']==0
        assert set(g.edges)==before


def test_junction_link_and_cycle_are_not_terminal_candidates():
    g=nx.Graph();pts={0:(0,0,0),1:(0,0,1),2:(0,100,0),3:(0,-100,0),4:(0,100,1),5:(0,-100,1)}
    g.add_nodes_from((n,dict(nm=np.array(p,float))) for n,p in pts.items())
    g.add_edges_from((a,b,dict(length=float(np.linalg.norm(g.nodes[a]['nm']-g.nodes[b]['nm']))))
                     for a,b in [(0,1),(0,2),(0,3),(1,4),(1,5),(2,4)])
    before=set(g.edges);rank=g.number_of_edges()-len(g)+nx.number_connected_components(g)
    result=prune_studs_direct(g,np.ones(6),2,np.zeros((1,1,1),np.uint8),[1,1,1])
    assert result['removed_studs']==0 and set(g.edges)==before
    assert g.number_of_edges()-len(g)+nx.number_connected_components(g)==rank


def test_each_round_retains_two_arms_and_does_not_delete_whole_component():
    g=nx.Graph()
    g.add_nodes_from((i,dict(nm=np.array(p,float))) for i,p in enumerate([(0,0,0),(1,0,0),(0,1,0),(0,0,1)]))
    g.add_edges_from((0,i,dict(length=1.)) for i in [1,2,3])
    report=prune_studs_direct(g,np.ones(4),2,np.zeros((1,1,1),np.uint8),[1,1,1])
    assert report['removed_studs']==1 and len(g)==3 and nx.is_connected(g)


def test_invalid_physical_parameters_are_rejected():
    for factor,spacing in [(-1,[1,1,1]),(2,[1,0,1]),(2,[1,1])]:
        g,r,m=bent_stud()
        with pytest.raises(ValueError):prune_studs_direct(g,r,factor,m,spacing)
