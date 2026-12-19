"""Opt-in Python adapter for caller-owned PyPIM clients. No implicit connection."""
from contextlib import contextmanager


@contextmanager
def attach(instance):
    """Yield a product channel without taking ownership of the remote instance."""
    instance.wait_for_ready()
    channel=instance.build_grpc_channel()
    try:
        yield channel
    finally:
        channel.close()


@contextmanager
def provision(client, *, product_name, product_version, security_settings=None):
    """Create a single dedicated product, yield its channel and retire it on exit."""
    if not all(isinstance(s,str) and s.strip() for s in (product_name,product_version)):
        raise ValueError("Specify a product and version before creating an instance.")
    options=dict(product_name=product_name,product_version=product_version)
    if security_settings is not None:
        options["security_settings"]=security_settings
    instance=client.create_instance(**options)
    try:
        with attach(instance) as channel:
            yield channel
    finally:
        instance.delete()
