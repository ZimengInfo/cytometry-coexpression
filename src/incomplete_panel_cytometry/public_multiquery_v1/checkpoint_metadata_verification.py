"""Strictly recognize an observed empty scvi serialization field; never waive parameter checks."""
def verified_parameter_keys(saved,best):
    keys=set(saved);expected=set(best)
    if keys==expected:
        return dict(saved)
    if keys!=expected|{'pyro_param_store'}:
        raise AssertionError('Unexpected or missing native parameter keys')
    store=saved['pyro_param_store']
    if not isinstance(store,dict) or set(store)!={'params','constraints'} or not isinstance(store['params'],dict) or not isinstance(store['constraints'],dict) or store['params'] or store['constraints']:
        raise AssertionError('Only a known completely empty serialization store is supported')
    return {key:saved[key] for key in best}
