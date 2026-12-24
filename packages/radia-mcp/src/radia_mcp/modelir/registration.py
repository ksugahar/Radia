"""Check that USD can resolve ModelIR applied schemas."""


def require_schema_registration():
    """Refuse to validate when USD cannot resolve ModelIR APIs."""
    from pxr import Plug, Usd

    if (
        Plug.Registry().GetPluginWithName("modelirPhysics") is None
        or Usd.SchemaRegistry().FindAppliedAPIPrimDefinition("ModelNameAPI") is None
    ):
        raise ValueError("Import radia_mcp.modelir.usd_io before opening USD")
