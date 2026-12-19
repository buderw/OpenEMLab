import pytest
from unittest.mock import Mock,call
from emlab.instances import attach,provision


def test_provision():
    client=Mock()
    security=object()
    with provision(client,product_name="mapdl",product_version="221",security_settings=security) as channel:
        channel.solve()
    assert client.mock_calls==[
        call.create_instance(product_name="mapdl",product_version="221",security_settings=security),
        call.create_instance().wait_for_ready(),call.create_instance().build_grpc_channel(),
        call.create_instance().build_grpc_channel().solve(),
        call.create_instance().build_grpc_channel().close(),call.create_instance().delete()]


@pytest.mark.parametrize("failure",["wait_for_ready","build_grpc_channel","solve","close"])
def test_cleanup(failure):
    client=Mock()
    instance=client.create_instance.return_value
    channel=instance.build_grpc_channel.return_value
    method=getattr(channel if failure in ("solve","close") else instance,failure)
    method.side_effect=RuntimeError("failed")
    with pytest.raises(RuntimeError,match="failed"):
        with provision(client,product_name="mapdl",product_version="221") as active:
            active.solve()
    instance.delete.assert_called_once_with()
    if failure in ("solve","close"):
        channel.close.assert_called_once_with()


def test_borrowed():
    instance=Mock()
    with attach(instance) as channel:
        channel.solve()
    channel.close.assert_called_once_with()
    instance.delete.assert_not_called()


def test_invalid():
    client=Mock()
    with pytest.raises(ValueError):
        with provision(client,product_name="",product_version="221"):
            pass
    client.create_instance.assert_not_called()
