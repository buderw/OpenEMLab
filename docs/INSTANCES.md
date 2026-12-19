# Optional PyPIM solver instances

This Python-only integration takes a configured client from the calling application. No connection is made when the module is imported. Neither CLI nor workbench settings can launch a product. Use only an authorized instance management service with available compute and product licensing. Provisioning can incur charges.

```python
from emlab.instances import provision, attach

def run_dedicated(client, product, version, settings, run_solver):
    with provision(client, product_name=product, product_version=version,
                   security_settings=settings) as channel:
        return run_solver(channel)

def run_existing(instance, run_solver):
    with attach(instance) as channel:
        return run_solver(channel)
```

Configure the client and requested product transport per [PyPIM security documentation](https://pypim.docs.pyansys.com/version/stable/security.html). The server controls the resulting product transport. Follow the [PyPIM usage guide](https://pypim.docs.pyansys.com/) for compatible product names and versions. Supply a product-specific callback that consumes the gRPC channel, finishes the analysis and collects results before returning. The adapter leaves the client open.

Provisioning waits for readiness, obtains a channel and requests deletion of the dedicated instance on context exit, including exceptions after creation. Attaching closes only the channel and leaves the existing instance running. A lost server connection or abrupt process termination can leave remote resources active. Check the service if cleanup fails.

[Offline tests](../tests/test_instances.py) use client doubles to check lifecycle and failure paths. No live service, product installation or account was exercised.
