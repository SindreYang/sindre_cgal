"""可复用特征、加权监督模型、分类邻域和原生评估。"""
import numpy as np
import pytest

from sindre_cgal.geometry_classification import (
    classify_weighted_features,
    classify_with_graphcut,
    classify_with_local_smoothing,
    evaluate_classification,
    get_cluster_classification_features,
    get_mesh_classification_features,
    get_pointset_multiscale_features,
    train_weighted_feature_classifier,
)


def cloud():
    x,y = np.meshgrid(np.linspace(0,1,8),np.linspace(0,1,8))
    return np.column_stack((x.ravel(),y.ravel(),.1*x.ravel()**2))


def test_point_generation_budgets_and_native_multiscale_names():
    p=cloud()
    first,names=get_pointset_multiscale_features(p,scales=1,voxel_size=.15)
    full,multi=get_pointset_multiscale_features(p,scales=2,voxel_size=.15)
    assert first.shape[0]==full.shape[0]==len(p) and len(multi)==full.shape[1]>first.shape[1]
    assert np.isfinite(first).all() and np.isfinite(full).all()
    assert len(names)==len(set(names)) and len(multi)==len(set(multi))
    with pytest.raises((ValueError,OverflowError)):
        get_pointset_multiscale_features(p,scales=2,voxel_size=1e-9)
    with pytest.raises(ValueError):
        get_pointset_multiscale_features(p,scales=3,voxel_size=100.)


def test_triangle_mesh_classification_feature_order():
    v=np.array([[0,0,0],[1,0,0],[0,1,0],[0,0,1.]],float)
    f=np.array([[0,2,1],[0,1,3],[0,3,2],[1,2,3]],int)
    matrix,names=get_mesh_classification_features((v,f),scales=2,voxel_size=.1)
    assert matrix.shape==(4,len(names)) and len(names)>=8
    assert np.isfinite(matrix).all()


def test_cluster_feature_native_statistics_and_row_mapping():
    points=np.array([[0,0,0],[0,0,3],[0,0,2],[0,0,7],[0,0,4]],float)
    rows,names_raw,names=get_cluster_classification_features(
        points,[9,9,1,-1,1],point_features=np.array([[1.],[3.],[6.],[99.],[10.]])
    )
    assert rows.tolist()==[1,9]
    np.testing.assert_allclose(names_raw[:,0],[2,2])
    np.testing.assert_allclose(names_raw[:,1],[2,3])
    np.testing.assert_allclose(names_raw[:,2],[8,2])
    np.testing.assert_allclose(names_raw[:,3],[4,1])
    assert len(names)==4


def test_manual_weighting_favors_high_or_low_native_scores():
    p=np.array([[.02],[.9]])
    labels,scores=classify_weighted_features(p,[1.],[[2],[0]],classes=[7,9])
    assert labels.tolist()==[7,9]
    assert scores[0,0]>scores[0,1] and scores[1,1]>scores[1,0]


def test_weight_training_uses_entire_small_class_and_rejects_useless_features():
    p=np.array([[.01],[.03],[.04],[.8],[.9],[.87],[9.]])
    ground_truth=[10,10,10,20,20,20,-1]
    ids,w,e,iou=train_weighted_feature_classifier(p,ground_truth,trials=8)
    assert ids.tolist()==[10,20] and w.shape==(1,) and e.shape==(2,1)
    labels,_=classify_weighted_features(p[:6],w,e,classes=ids)
    assert labels.tolist()==ground_truth[:6]
    assert 0.9<=iou<=1.
    with pytest.raises(ValueError,match="distinguishes"):
        train_weighted_feature_classifier(np.ones_like(p),ground_truth,trials=8)


@pytest.mark.parametrize("mode", ["local","graphcut"])
def test_native_label_refinement_and_validation(mode):
    p=cloud()
    scores=np.tile([.99,.01],(len(p),1))
    scores[19]=[.05,.95]
    if mode=="local":
        labels=classify_with_local_smoothing(p,scores,neighbors=7,classes=[5,8])
    else:
        labels=classify_with_graphcut(p,scores,neighbors=7,strength=9.,classes=[5,8])
    assert labels.shape==(len(p),) and labels.dtype==np.int32
    assert labels[19]==5 and np.count_nonzero(labels==5)>60
    with pytest.raises(ValueError):
        classify_with_graphcut(np.column_stack((p[:,0],np.zeros(len(p)),p[:,2])),
            scores,neighbors=4)


def test_native_evaluation_confusion_ground_truth_rows_and_ignore():
    ids,conf,details,summary=evaluate_classification([10,10,20,-1,20],[10,20,20,10,-1])
    assert ids.tolist()==[10,20]
    np.testing.assert_array_equal(conf,[[1,1],[0,1]])
    assert details.shape==(2,4)
    np.testing.assert_allclose(details, [[1., .5, 2./3., .5], [.5, 1., 2./3., .5]])
    assert summary[0]==pytest.approx(2./3.)
    assert summary[1]==pytest.approx(2./3.)
    assert summary[2]==pytest.approx(.5)
    with pytest.raises(ValueError):
        evaluate_classification([-1],[-1],classes=[10,20])


def test_native_evaluation_preserves_custom_class_axis_order_and_undefined_metrics():
    ids, confusion, metrics, summary = evaluate_classification(
        [10, 10, 20, -1, 20], [10, 20, 20, 99, -1], classes=[20, 99, 10],
    )
    np.testing.assert_array_equal(ids, [20, 99, 10])
    np.testing.assert_array_equal(confusion, [[1, 0, 0], [0, 0, 0], [1, 0, 1]])
    np.testing.assert_allclose(metrics[[0, 2]], [[.5, 1., 2./3., .5], [1., .5, 2./3., .5]])
    assert np.isnan(metrics[1]).all()
    np.testing.assert_allclose(summary, [2./3., 2./3., .5])
