# 

# Identity

`transform` copies the input vector $`x`$ to an equally long output
vector $`y=x`$. This can connect two sets of parameter indices while
preserving their values.

For an input direction $`\dot x`$, `dtransform` copies
$`\dot y=\dot x`$. If the loss has output gradient $`g`$, `update_grad`
adds $`g`$ to the input gradient. `update_dgrad` adds the directional
change $`\dot g`$ to the input directional gradient.

`jacobian` forms the identity matrix $`I_{\dim(x)}`$, which `outcomes`
exposes as `jacobian`.

Implementation in `src/transformations/identity.h`.
