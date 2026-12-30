# Staggered layers is currently in *Alpha*.

![Icon](https://cdn.discordapp.com/attachments/1087393628420329585/1332429863180570735/staggered_layers_icon.png?ex=67953982&is=6793e802&hm=192dffcbf898bed5a9700a7cc6cc879413b1216aad2f0e97845a6d751f2be7be&)

---

## If you find an issue or encounter a bug that is not on this list, please let us know by either:
#### - Opening an issue on this GitHub repo
#### - Sending an Email to `vipul@createinc.dev`
#### - Sending a Direct Message on Discord to `Divide#4615` or `Xero#1678`

-----

# Known Issues:
- Staggared layers does not take in to account the slope of a wall, leading to `Inner-wall`s getting staggared even when visible from above ( [img1](https://cdn.discordapp.com/attachments/1314975632236609651/1332410916154773504/image.png?ex=679527dd&is=6793d65d&hm=683e08e6b6629974bc8bc11e14b9d0acd0e23335eafebeb43ede828c2acea57e&) | [img2](https://cdn.discordapp.com/attachments/1314975632236609651/1332410869975486484/image.png?ex=679527d2&is=6793d652&hm=8196be2e6b31e7202fb11f628ae4aa1d9deed9f4daa41bb414cecefff1a6448f&) )
- When `only_one_wall_first_layer` is **enabled**, the flowrate adjustment to correct for the lifted `Inner-wall`s is not correctly applied ( [img1](https://cdn.discordapp.com/attachments/1314975632236609651/1332410869975486484/image.png?ex=679527d2&is=6793d652&hm=8196be2e6b31e7202fb11f628ae4aa1d9deed9f4daa41bb414cecefff1a6448f&) | [img2](https://cdn.discordapp.com/attachments/1314975632236609651/1332422246735548478/image.png?ex=6795326a&is=6793e0ea&hm=02358016b0ae7c4d39cca76d1d926fe2cb2e3ee659517d519542c3c06a07471f&) )
- Orca slicer layer preview sees 1 layer as multiple different layers (usually 3, (lower walls, raised walls, infill). Sometimes 2, (lower walls and infill, raised walls)) (this is worsened if an object has 2 seperate sections of `outer-walls` as they get treated as seperate 'towers')
- Only the first and the last layer of an object are handled: a wall that starts over a bridge, on a step or on a slope, or that ends under a local top surface, is still raised by half a layer there.

# How the edges are handled
Every other wall (2nd, 4th, ...) is raised by half a layer height `h`. On an object of `n` layers (raft layers not counted, at least 4):
- layer 0 and layer `n-1` are printed normally;
- layer 1 is raised and printed with 1.5x flow, filling `h` to `2.5h`;
- layers 2 to `n-3` are raised with normal flow;
- layer `n-2` is not raised and printed with 0.5x flow, closing the half-layer gap up to `(n-1)h`.

The walls around holes are staggered by the same rule. `staggered_perimeters_flow_ratio` multiplies the flow of the staggered walls on layers 1 to `n-2`, on top of the 1.5x and 0.5x above.

# Incompatible settings: 
- `Adaptive Layer Height` is not currently supported
- `Initial_layer_print_height` & `Layer_height` must currently be the same
