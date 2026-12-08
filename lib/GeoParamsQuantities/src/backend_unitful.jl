# Install the Unitful backend's dispatch layer. This runs after every generic definition
# exists, because the generated methods mention `GeoUnit`, `GeoUnits` and the
# nondimensionalization entry points in their signatures.
@backend_methods Unitful.Quantity
@backend_arithmetic Unitful.Quantity
@backend_transformations Unitful.Quantity Unitful.FreeUnits
