import typing

import cython
import numpy as np
from cython.cimports.eggman import cy_eggman as cye  # type: ignore

if not cython.compiled and typing.TYPE_CHECKING:
    # Allow editor LSP to find existing compiled code...
    from eggman import Ellipse, Orbit
else:  # ...but provide the real cimports during compilation
    from cython.cimports.eggman.cy_eggman import Ellipse, Orbit  # type: ignore


@cython.cclass
class Shape:
    '''A wrapper class for the C++ class Biellipsoid, with some added convenience functions.

    The biellipsoid consists of two tri-axial ellipsoids which share radii along the y and z axis
    but not necessarily the x axis, which are joined along the y-z plane, rotated arbitrarily, and
    then shifted to some position.

    For these calculations, three reference frames are used -- the conversion functions are exposed
    mainly for debugging purposes.  The frames are:

    :View Frame: This is the native frame users will be operating in. It is easiest to think of
        +x as being "right", +y as "up", and +z as "towards the viewer".
    :Aligned Frame: This is the frame in which the forward vector points in the +x,
        the up vector points in the +y, and the side vector points in the +z directions.  The
        rotation matrix of the biellipsoid rotates points from this frame to the view frame.
    :Sphere Frame: In this frame, the biellipsoid is a unit sphere.  This is a non-linear
        transform from the aligned frame, scaling y and z by r_up and r_side respectively,
        and x by r_forward or r_backward depending on whether x > 0.  Many geometric
        calculations amount to transforming to this frame, finding some point, line, or plane,
        and then transforming back to the view space.
    '''
    cshape: cye.CShape

    @property
    def area(self):
        '''The area of the shape in the view frame.'''
        return self.cshape.get_area()

    @property
    def r_forward(self):
        '''The forward radius of the object; the +x direction for an identity rotation matrix.'''
        return self.cshape.r_forward

    @property
    def r_back(self):
        '''The forward radius of the object; the -x direction for an identity rotation matrix.'''
        return self.cshape.r_back

    @property
    def r_up(self):
        '''The upward radius of the object; the y axis for an identity rotation matrix.'''
        return self.cshape.r_up

    @property
    def r_side(self):
        '''The upward radius of the object; the z axis for an identity rotation matrix.'''
        return self.cshape.r_side

    @property
    def position(self):
        '''The position of the center of the biellipsoid, as a numpy array.'''
        return np.array([self.cshape.position.x, self.cshape.position.y, self.cshape.position.z])

    @property
    def radii(self):
        '''The forward, backward, up, and side radii of the bielipsoid, as a numpy array.'''
        return np.array(
            [self.cshape.r_forward, self.cshape.r_back, self.cshape.r_up, self.cshape.r_side])

    @property
    def rot(self):
        '''The rotation matrix of the biellipsoid, a 3x3 numpy array, which transforms points
            from aligned to view space.'''
        return np.array([
            [self.cshape.rot.xx, self.cshape.rot.xy, self.cshape.rot.xz],
            [self.cshape.rot.yx, self.cshape.rot.yy, self.cshape.rot.yz],
            [self.cshape.rot.zx, self.cshape.rot.zy, self.cshape.rot.zz],
        ])

    @property
    def forward(self):
        '''The forward vector in view space.'''
        return np.array([self.cshape.rot.xx, self.cshape.rot.yx, self.cshape.rot.zx])

    @property
    def up(self):
        '''The biellipsoid's up (along the poles) vector in view space.'''
        return np.array([self.cshape.rot.xy, self.cshape.rot.yy, self.cshape.rot.zy])

    @property
    def side(self):
        '''The biellipsoid's side (forward cross up) vector in view space.'''
        return np.array([self.cshape.rot.xz, self.cshape.rot.yz, self.cshape.rot.zz])

    @property
    def limb_forward(self):
        '''The ellipse defining the limb (visible edge) of the Biellipsoid on its forward half.'''
        ell: cye.Cellipse = self.cshape.f_limb
        return Ellipse(
            np.array([ell.e1.x, ell.e1.y, ell.e1.z]),
            np.array([ell.e2.x, ell.e2.y, ell.e2.z]),
        )

    @property
    def limb_back(self):
        '''The ellipse defining the limb (visible edge) of the Biellipsoid on its back half.'''
        ell: cye.CEllipse = self.cshape.b_limb
        return Ellipse(
            np.array([ell.e1.x, ell.e1.y, ell.e1.z]),
            np.array([ell.e2.x, ell.e2.y, ell.e2.z]),
        )

    @property
    def joint(self):
        '''The ellipse around the surface of the planet within the plane that joins the two
            half-ellipsoids that make up the biellipsoid.'''
        split: cye.CEllipse = self.cshape.joint
        return Ellipse(
            np.array([split.e1.x, split.e1.y, split.e1.z]),
            np.array([split.e2.x, split.e2.y, split.e2.z]),
        )

    def __init__(
            self,
            r_forward: float,
            r_back: float,
            r_up: float,
            r_side: float,
            theta: float = 0,
            phi: float = 0,
            gamma: float = 0,
            ci: float = -2,
            x: float = 0,
            y: float = 0,
            z: float = 0):
        '''Define a biellipsoid in terms of it's origin position, rotation angles, and radii.

        Args:
            r_forward: The forward radius of the object -- along the +x direction for an identity
                rotation matrix.
            r_back: The forward radius of the object -- along the -x direction for an identity
                rotation matrix.
            r_up: The upward radius of the object -- along the y axis for an identity rotation
                matrix.
            r_side: The upward radius of the object -- along the z axis for an identity rotation
                matrix.
            theta: The counter-clockwise rotation of the biellipsoid around the z axis.
            phi: The counter-clockwise rotation of the biellipsoid around the y axis.
            gamma: The counter-clockwise rotation of the biellipsoid around the x axis.
            ci: The cosine of the inclination of the orbit.  This is used only to reorient the
                object along its orbit at the current position.  If the object should not be
                rotated with its current position, set as -2.
            x: The x position of the biellipsoid, in view space.
            y: The y position of the biellipsoid, in view space.
            z: The z position of the biellipsoid, in view space.
        '''
        self.cshape = cye.CShape(r_forward, r_back, r_up, r_side)
        loc: cye.Vec3 = cye.Vec3(x, y, z)
        self.cshape.set_position(loc)
        self.cshape.set_rotation(theta, phi, gamma, ci)

    def set_rotation(self, theta: float, phi: float, gamma: float, ci: float = -2):
        '''Sets the rotation of the biellipsoid to the new given values. The first three arguments
            are Euler angles around the z, y, and x axes respectively, applied in reverse order.
            If the final argument is between 0 and 1, the biellipsoid will further be rotated
            along its orbit.

        Args:
            theta: The counter-clockwise rotation of the biellipsoid around the z axis.
            phi: The counter-clockwise rotation of the biellipsoid around the y axis.
            gamma: The counter-clockwise rotation of the biellipsoid around the x axis.
            ci: The cosine of the inclination of the orbit.  This is used only to reorient the
                object along its orbit at the current position.  If the object should not be
                rotated with its current position, set as -2.'''
        self.cshape.set_rotation(theta, phi, gamma, ci)

    def set_position(self, x: float, y: float, z: float):
        '''Set the position of the biellipsoid.  Note that this will not update the rotation of
            the object with its orbit; if this is desired, users should call set_rotation next.'''
        position: cye.Vec3 = cye.Vec3(x, y, z)
        self.cshape.set_position(position)

    def position_from_orbit(
            self, t: float, orb: Orbit, rotate_with_orbit: bool = False, origin=[0, 0, 0]):
        cython.declare(loc=cye.Vec3)
        loc = cye.Vec3(origin[0], origin[1], origin[2])
        return self.cshape.position_from_orbit(t, orb.corbit, rotate_with_orbit, loc)

    def is_visible(self, x: float, y: float, z: float):
        '''Determines whether a the given point is 'visible' from the view plane; that is, whether
            a straight ray from the given point extending in the -z direction does NOT pass through
            the biellipsoid.'''
        loc: cye.Vec3 = cye.Vec3(x, y, z)
        return self.cshape.is_visible(loc)

    def is_forward(self, x: float, y: float, z: float):
        '''Determines whether a point is on the forward half of the biellipsoid or the backwards
            half.  The point does not need to be on the surface of the biellipsoid, as it will be
            compared against the joining plane.'''
        loc: cye.Vec3 = cye.Vec3(x, y, z)
        return self.cshape.is_forward(loc)

    def is_forward_2d(self, x: float, y: float, local: cython.bint = False):
        '''Determines whether the point closest to the viewer (lowest z) on the surface of the
            biellipsoid at [x, y] is on the forward half of the biellipsoid or the backwards half.
            This is similar to `is_forward` but is faster than using raycast to find the
            intersection point and subsequently call is_forward.

            Returns false if there are no points on the Biellipsoid at [x, y].'''
        return self.cshape.is_forward_2d(x, y, local)

    def x_bounds(self):
        '''Returns the maximum and minimum extent of the biellipsoid in the x direction.'''
        b: cye.Bounds = self.cshape.x_bounds()
        return np.array([b.min, b.max])

    def y_bounds(self):
        '''Returns the maximum and minimum extent of the biellipsoid in the y direction.'''
        b: cye.Bounds = self.cshape.y_bounds()
        return np.array([b.min, b.max])

    def slice_ylimits(self, x: float):
        '''For a given x, returns the largest and smallest values of y for which there is some z
            such that [x, y, z] is on the biellipsoid.  This is useful for computing integrals in
            view-space.'''
        b: cye.Bounds = self.cshape.slice_ylimits(x)
        return np.array([b.min, b.max])

    def line_intersects(self, x, y, ring_front: cython.bint = True):
        '''Determines whether the line passing through [x, y, 0] in the +/-z direction passes
            through the biellipsoid.'''
        cython.declare(i=int, j=int)
        types = [float, np.float64, np.float32, np.int32, np.int64, int]
        if type(x) in types and type(y) in types:
            if self.r_up == 0:
                hit, loc, _ = self.raycast(x, y)
                loc = self.sphere_to_world(loc) - self.position
                return hit and ((loc[2] > 0) == ring_front)
            return self.cshape.line_intersects(x, y)
        x = np.atleast_1d(x)
        y = np.atleast_1d(y)
        assert x.ndim == 1 and y.ndim == 1

        output = np.zeros((x.shape[0], y.shape[0]), dtype=np.double)
        x_view: cye.Array1d_f64 = x
        y_view: cye.Array1d_f64 = y
        output_view: cye.Array2d_f64 = output

        if self.r_up == 0:
            for i in range(x_view.shape[0]):
                for j in range(y_view.shape[0]):
                    hit, loc, _ = self.raycast(x_view[i], y_view[j])
                    loc = self.sphere_to_world(loc) - self.position
                    output_view[i, j] = hit and ((loc[2] > 0) == ring_front)
        else:
            for i in range(x_view.shape[0]):
                for j in range(y_view.shape[0]):
                    output_view[i, j] = self.cshape.line_intersects(x_view[i], y_view[j])
        return output

    def raycast(self, x: float, y: float):
        mu: float = 0.
        loc: cye.Vec3 = cye.Vec3()
        hit = self.cshape.raycast(x, y, cython.address(mu), cython.address(loc))
        return hit, np.array([loc.x, loc.y, loc.z]), mu

    def world_to_aligned(self, loc):
        v: cye.Vec3 = cye.Vec3(loc[0], loc[1], loc[2])
        v = self.cshape.world_to_aligned(v)
        return np.array([v.x, v.y, v.z])

    def world_to_sphere(self, loc):
        v: cye.Vec3 = cye.Vec3(loc[0], loc[1], loc[2])
        v = self.cshape.world_to_sphere(v)
        return np.array([v.x, v.y, v.z])

    def aligned_to_world(self, loc):
        v: cye.Vec3 = cye.Vec3(loc[0], loc[1], loc[2])
        v = self.cshape.aligned_to_world(v)
        return np.array([v.x, v.y, v.z])

    def aligned_to_sphere(self, loc):
        v: cye.Vec3 = cye.Vec3(loc[0], loc[1], loc[2])
        v = self.cshape.aligned_to_sphere(v)
        return np.array([v.x, v.y, v.z])

    def sphere_to_world(self, loc):
        v: cye.Vec3 = cye.Vec3(loc[0], loc[1], loc[2])
        v = self.cshape.sphere_to_world(v)
        return np.array([v.x, v.y, v.z])

    def sphere_to_aligned(self, loc):
        v: cye.Vec3 = cye.Vec3(loc[0], loc[1], loc[2])
        v = self.cshape.sphere_to_aligned(v)
        return np.array([v.x, v.y, v.z])

    def principal_axes(self):
        '''Get the principle axes from a biellipsoid, for visualization and testing purposes.'''
        forward = self.rot @ np.diag([self.r_forward, self.r_up, self.r_side])
        back = self.rot @ np.diag([-self.r_back, self.r_up, self.r_side])
        return np.hstack([forward[:, :1], back])

    def meridians(self, axis=0, res=200):
        '''Get the positions of the equator and 90-degree meridians on the biellipsoid.'''
        axes = self.principal_axes()
        forward = axes[:, 0]
        t = np.linspace(0, 2 * np.pi, res)[:, None]
        if axis == 0:
            u = np.cos(t) * axes[:, 2] + np.sin(t) * axes[:, 3]
            v = np.cos(t) * axes[:, 2] + np.sin(t) * axes[:, 3]
        elif axis == 1:
            u = np.cos(t) * axes[:, 0] + np.sin(t) * axes[:, 3]
            v = np.cos(t) * axes[:, 1] + np.sin(t) * axes[:, 3]
        elif axis == 2:
            u = np.cos(t) * axes[:, 0] + np.sin(t) * axes[:, 2]
            v = np.cos(t) * axes[:, 1] + np.sin(t) * axes[:, 2]
        else:
            raise ValueError(f"Axis must be 0, 1, or 2, not {axis}.")
        u = u[u.dot(forward) > 0]
        v = v[v.dot(forward) <= 0]
        result = np.vstack([u, v])
        result = np.vstack([result, result[0]])
        result = np.array(sorted(result, key=lambda x: np.arctan2(x[1], x[0])))
        return result.T + self.position[:, None]

    def outline(self, res=200, yrange=False):
        if self.r_up <= 0:
            return self.r_forward.outline()

        if yrange:
            xmin, xmax = self.x_bounds()
            x = np.linspace(xmin, xmax, res)
            ymin = []
            ymax = []
            for xi in x:
                bounds = self.slice_ylimits(xi)
                ymin.append(bounds[0])
                ymax.append(bounds[1])
            return x, np.array(ymin), np.array(ymax)
        else:
            xyz1 = self.limb_forward.outline(res, dir=self.forward, method="angles")
            xyz2 = self.limb_back.outline(res, dir=-self.forward, method="angles")
            result = np.vstack([xyz1, xyz2])
            result = sorted(result, key=lambda x: np.arctan2(x[1], x[0]))
            result = np.vstack([result, result[0]])
            return np.array(result).T + self.position[:, None]

    def plot_axes(self, colors=['red', 'green', 'blue', 'orange'], labels=None, axis=None, **args):
        from matplotlib import pyplot as plt

        ax = plt.gca() if axis is None else axis
        if labels is None:
            labels = 4 * [None]

        if self.r_up <= 0:
            argsl = [dict(color=colors[i], label=labels[i]) | args for i in range(4)]
            self.limb_forward.plot_vectors(self.position[:3], ax, argsl[1], argsl[0])
            self.limb_back.plot_vectors(self.position[:3], ax, argsl[1], argsl[0])
        else:
            x0, y0, _ = self.position
            axes = self.principal_axes()
            args.setdefault('alpha', .3)
            args.setdefault('zorder', -1)
            for i in range(4):
                args['color'] = colors[i]
                args['label'] = labels[i]
                ax.plot([x0, x0 + axes[0, i]], [y0, y0 + axes[1, i]], **args)

    def plot_outline(self, res=200, axis=None, **args):
        from matplotlib import pyplot as plt

        ax = plt.gca() if axis is None else axis
        if self.r_up <= 0:
            self.limb_forward.plot_outline(res, self.position[:2], axis=ax, **args)
            self.limb_back.plot_outline(res, self.position[:2], axis=ax, **args)
        else:
            x, y, _ = self.outline(res)
            ax.plot(x, y, **args)

    def plot_area(self, res=200, axis=None, ring_front=None, **args):
        from matplotlib import pyplot as plt

        if self.r_up <= 0:
            if ring_front is not None:
                dir = np.array([0., 0., -1 if ring_front else 1])
            else:
                dir = None
            # Shape is a ring, make outline that cuts out center
            dir = np.array(dir)
            xo, yo, _ = self.limb_forward.outline(res=res, dir=dir).T
            xi, yi, _ = self.limb_back.outline(res=res, dir=dir).T
            x = np.concatenate([xo, xi[::-1]]) + self.position[0]
            y = np.concatenate([yo, yi[::-1]]) + self.position[1]
        else:
            x, y, z = self.outline(res, False)
        args.setdefault('color', 'silver')
        args.setdefault('zorder', -2)
        ax = plt.gca() if axis is None else axis
        ax.fill(x, y, **args)

    def plot_meridians(
            self,
            res=200,
            visible_only=True,
            axis=None,
            eq_args=dict(),
            prime_args=dict(),
            front_args=dict(),
    ) -> None:
        from matplotlib import pyplot as plt

        assert self.r_up > 0, "This is a ring, which does not have meridians."

        ax = plt.gca() if axis is None else axis
        for i, args in enumerate([prime_args, eq_args, front_args]):
            if args is not None:
                args = args.copy()
                args.setdefault('color', ['red', 'blue', 'orange'][i])
                merid = self.meridians(i, res)
                if visible_only:
                    mask = np.array([not self.is_visible(j[0], j[1], j[2] + 1e-6) for j in merid.T])
                    mask = np.vstack([mask] * 3)
                    merid = np.ma.masked_where(mask, merid)
                ax.plot(merid[0], merid[1], **args)
