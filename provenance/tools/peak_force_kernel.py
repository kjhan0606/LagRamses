import numpy as np

# Shell theorem for a normalized spherical window proportional to (1-t^2)^3.
# Return its enclosed fraction divided by distance cubed, including d=0.
def kernel(d, radius):
    u = (d/radius)**2
    return np.where(u <= 1, (315/16)/radius**3 * (1/3-u*(3/5-u*(3/7-u/9))),
                    np.maximum(d,radius)**-3.)
