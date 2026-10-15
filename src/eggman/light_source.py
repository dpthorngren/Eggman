import typing
from enum import Enum

import cython
import numpy as np
# Cython cimports (LSP cannot process)
from cython.cimports.eggman import cy_eggman as cye  # type: ignore

if not cython.compiled and typing.TYPE_CHECKING:
    # Allow editor LSP to find existing compiled code...
    SourceType = Enum(
        "SourceType",
        ["NoEmission", "Lambertian", "QuadraticLimb", "NonLinearLimb", "DayNight", "EmissionMap"])
    from eggman import Shape
else:  # ...but provide the real cimports during compilation
    from cython.cimports.eggman.cy_eggman import Shape, SourceType  # type: ignore


@cython.cclass
class LightSource:
    '''Describes the emission of an object, so that the brightness at a given
    point can be quickly looked up. The source must be one of the following
    types, with the correct number of parameters provided:

    ``no_emission``
        0 parameters.  completely dark, always returns zero.

    ``lambertian``
        1 parameter: the brightness.  Uniform emission of light across the surface.

    ``quadratic_limb``
        3 parameters: the overall brightness and the two limb darkening
        coefficients.  A source with limb darkening using the quadratic functional form.

    ``nonlinear_limb``
        5 parameters: the overall brightness and four limb darkening
        coefficients.  A source with limb darkening using the nonlinear functional form.

    ``day_night``
        2 parameters: the day side brightness and the night-side brightness. What
        it says on the tin, but note that this is much more efficient than an emission map.

    ``emission map``
        2 parameters: the azimuthal and longitudinal resolution of the grid.
        Interpolates the brightness on a grid of values provided by the user.  Extremely general,
        but much slower than other methods. Default grid values are zero, the user must set them
        by calling :func:`eggman.LightSource.set_emission_map`.

    Note that brightnesses are before accounting for surface area, so that e.g. the total
    apparent brightness of a lambertian unit sphere is 2*pi*brightness.
    '''
    csource: cye.LightSource

    _source_type_names_ = [
        'no_emission', 'lambertian', 'quadratic_limb', 'nonlinear_limb', 'day_night', 'emission_map'
    ]
    _source_n_params_ = [0, 1, 3, 5, 2, 2]
    _source_enum_ = [
        SourceType.NoEmission,
        cye.SourceType.Lambertian,
        cye.SourceType.QuadraticLimb,
        cye.SourceType.NonLinearLimb,
        cye.SourceType.DayNight,
        cye.SourceType.EmissionMap,
    ]

    @property
    def source_type(self):
        '''The type of the source as a string.'''
        return self._source_type_names_[self.csource.stype]

    @property
    def source_type_code(self):
        '''The type of the source as an integer.'''
        return self.csource.stype

    @property
    def source_params(self):
        '''The parameters of the source (e.g. limb darkening parameters).'''
        return np.array(self.csource.params)[:self._source_n_params_[self.source_type_code]]

    @property
    def limb_norm(self):
        '''The normalization constant of the source.'''
        return self.csource.limb_norm

    @property
    def n(self):
        '''The number of points along the longitudinal axis defining the emission map (-1 if this
        source does not use an emission map).'''
        return self.csource.get_n()

    @property
    def m(self):
        '''The number of points along the latitudinal axis defining the emission map, not including
        the two poles (-1 if this source does not use an emission map).'''
        return self.csource.get_m()

    @property
    def map_size(self):
        '''The total number of points in of the emission map, equal to m*n + 2.'''
        return self.csource.get_map_size()

    def __init__(self, source_type: str, source_params: list[float]):
        '''Create a new source object with the given type and parameters.

        Args:
            source_type: a string descrubing the type of source to use. See class documentation
                for the list of valid options.
            source_params: a list or array of parameters of the source. See class documentation
                for how many params are required for each type.
        '''
        source_type = source_type.lower().strip()
        assert source_type in self._source_type_names_, \
            f"Error: unknown source_type {source_type}, must be one of {self._source_type_names_}"

        # Check the number of parameters given matches the required number
        source_code: cye.SourceType = self._source_enum_[self._source_type_names_.index(
            source_type)]
        n_params = len(source_params)
        expect_n_params = self._source_n_params_[source_code]
        if source_type in ['quadratic_limb', 'nonlinear_limb'] and n_params == expect_n_params - 1:
            source_params.insert(0, 1 / np.pi)
            n_params += 1
        assert len(source_params) == expect_n_params, \
            f"Error: wrong number of source parameters; should be {expect_n_params},"\
            f"was {n_params}."

        # Create a c-readable form of the source parameters
        source_params_c: cye.Array_SourceParams = [0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0.]
        for i, p in enumerate(source_params):
            source_params_c[i] = p
        self.csource = cye.CLightSource(source_code, source_params_c)

    def get_brightness(self, x, y, bell: Shape, ring_front: cython.bint = True):
        cython.declare(i=int, j=int)

        types = [float, np.float64, np.float32, np.int32, np.int64, int]
        if type(x) in types and type(y) in types:
            if bell.r_up == 0:
                loc = bell.raycast(x, y)[1]
                loc = bell.sphere_to_world(loc) - bell.position
                if ring_front != loc[2] > 0.:
                    return 0.
            return self.csource.get_brightness(x, y, bell.cshape)
        x = np.atleast_1d(x)
        y = np.atleast_1d(y)
        assert x.ndim == 1 and y.ndim == 1

        output = np.zeros((x.shape[0], y.shape[0]), dtype=np.double)
        x_view: cye.Array1d_f64 = x
        y_view: cye.Array1d_f64 = y
        output_view: cye.Array2d_f64 = output

        for i in range(x_view.shape[0]):
            for j in range(y_view.shape[0]):
                if bell.r_up == 0:
                    loc = bell.raycast(x_view[i], y_view[j])[1]
                    loc = bell.sphere_to_world(loc) - bell.position
                    if ring_front != loc[2] > 0.:
                        output_view[i, j] = 0.
                        continue
                output_view[i, j] = self.csource.get_brightness(x_view[i], y_view[j], bell.cshape)
        return output

    def get_brightness_sphere(self, x, y):
        cython.declare(i=int, j=int)
        types = [float, np.float64, np.float32, np.int32, np.int64, int]
        if type(x) in types and type(y) in types:
            return self.csource.get_brightness_sphere(x, y)
        x = np.atleast_1d(x)
        y = np.atleast_1d(y)
        assert x.ndim == 1 and y.ndim == 1

        output = np.zeros((len(x), len(y)), dtype=np.double)
        x_view: cye.Array1d_f64 = x
        y_view: cye.Array1d_f64 = y
        output_view: cye.Array2d_f64 = output

        for i in range(x_view.shape[0]):
            for j in range(y_view.shape[0]):
                output_view[i, j] = self.csource.get_brightness_sphere(x_view[i], y_view[j])
        return output

    def get_emission_grid(self) -> np.ndarray:
        '''Get the full array of locations of the emission map points.'''
        results = [self.get_emission_location(i) for i in range(self.map_size)]
        return np.array(results)

    def get_emission_point(self, i: int) -> float:
        '''Get the value of the emission map's i'th grid point.

        Args:
            i: the index of the point.  Must be an int between 0 and ``map_size``.

        Returns: The value of the i'th grid point as a float.
        '''
        return self.csource.get_emission_point(i)

    def set_emission_point(self, i: int, value: float) -> None:
        '''Set the value of the i'th emission_map grid point.

        Args:
            i: the index of the point.  Must be an int between 0 and ``map_size``.
            value: the new value for that grid point, as a float.
        '''
        self.csource.set_emission_point(i, value)

    def get_emission_location(self, i: int) -> np.ndarray:
        '''Get the location on the unit sphere corresponding to the i'th emission_map grid point.

        Args:
            i: the index of the point.  Must be an int between 0 and ``map_size``.

        Returns: a 1-d numpy array of size 3 containing the x, y, and z coordinates of the
            requested point.  This vector always has a length of 1.
        '''
        cython.declare(loc=cye.Vec3)
        loc = self.csource.get_emission_location(i)
        return np.array([loc.x, loc.y, loc.z])

    def set_emission_map(self, func: typing.Callable) -> np.ndarray:
        '''Set the emission map using an emission mapping function.

        Args:
            func: a function that maps locations on the unit sphere to brightness values.  It
            should accept 3 arguments (x, y, and z coordinates) and return a single float.

        Returns: An array of the values computed from the function at the grid points.
        '''
        cython.declare(i=int, loc=cye.Vec3, value=float)
        result = np.full(self.csource.get_map_size(), np.nan)
        for i in range(self.csource.get_map_size()):
            loc = self.csource.get_emission_location(i)
            value = func(loc.x, loc.y, loc.z)
            result[i] = value
            self.csource.set_emission_point(i, value)
        return result

    def interp_emission(self, x: float, y: float, z: float) -> float:
        '''Interpolate the emission map at the given (x, y, z) coordinates.

        Note that the coordinates provided will be clamped onto the surface of the unit sphere in
        cylindrical coordinates (not spherical), with y as the up-down direction.

        Args:
            x: the first coordinate point to interpolate on.
            y: the second coordinate point to interpolate on, which will be clamped to [-1, 1].
            z: the third coordinate point to interpolate on.

        Returns: The interpolated value as a float.
        '''
        cython.declare(loc=cye.Vec3)
        loc = cye.Vec3(x, y, z)
        return self.csource.interp_emission(loc)

    def plot_brightness(self, shp=None, res=400, axis=None, ring_front=True, **args):
        from matplotlib import pyplot as plt
        from matplotlib.colors import ListedColormap

        if shp is None:
            shp = Shape(1, 1, 1, 1)

        xlim = shp.x_bounds()
        ylim = shp.y_bounds()
        x = np.linspace(xlim[0], xlim[1], res)
        y = np.linspace(ylim[0], ylim[1], res)

        if self.source_type_code != 0:
            brightness = self.get_brightness(x, y, shp, ring_front)
            brightness = np.ma.masked_equal(brightness, 0.)
        else:
            brightness = shp.line_intersects(x, y, ring_front)
            brightness = np.ma.masked_equal(brightness, 0.)
            brightness *= 0.

        # Setting color works badly with masked array inputs, swap for a cmap
        if 'color' in args.keys():
            args['cmap'] = ListedColormap([args['color']] * 2)
            del args['color']
        # Other plotting defaults
        args.setdefault('cmap', 'autumn')
        args.setdefault('shading', 'gouraud')
        args.setdefault('snap', True)
        if axis is None:
            axis = plt.gca()
        axis.pcolormesh(x, y, brightness.T, **args)
