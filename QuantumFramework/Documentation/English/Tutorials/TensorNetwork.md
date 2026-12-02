---
Template: TechNote
Name: TensorNetwork
Title: 06. Tensor Network
Context: Wolfram`QuantumFramework`
ContextPath: [Wolfram`TensorNetworks`]
CellContext: Global`
Paclet: Wolfram/QuantumFramework
URI: Wolfram/QuantumFramework/tutorial/TensorNetwork
RelatedGuides: [WolframQuantumComputationFramework]
---

<!-- #| style: DefinitionBox -->
|   |   |
|---|---|
| [QuantumCircuitOperator]()[…]["TensorNetwork"] | returns the tensor network of a circuit |
| [QuantumCircuitOperator]()[…]["TensorNetworkGraph"] | returns the annotated graph form of a circuit's tensor network |
| [TensorNetworkIndexGraph]()[…] | transforms a tensor network graph into a new graph with indices as vertices |
| [TensorNetworkFreeIndices]()[…] | returns free indices in a tensor network |
| [TensorNetworkContract]()[…] | contracts indices in a tensor network |

<!-- #| style: MathCaption -->
Create a quantum circuit:

```wl
circuit = 
  QuantumCircuitOperator[{"S", "H" -> 2, "X" -> 3, "CNOT", 
    "SWAP" -> {2, 3}, {1}, {2}, {3}}];
circuit["Diagram"]
```

In the Wolfram Quantum Framework, measurement outcomes are recorded in an ancillary quantum register (serving as a detector), so the complete circuit diagram includes both the system and this detector subsystem.

```wl
circuit["Diagram", "ShowExtraQudits" -> True]
```

The first measurement result is stored in wire index 0, with subsequent results assigned to decreasing (negative) wire indices.

Returns the tensor network representation corresponding to the given quantum circuit:

```wl
tn = circuit["TensorNetwork"]
```

And the annotated graph representation of the same tensor network:

```wl
net = circuit["TensorNetworkGraph", 
  GraphLayout -> {"LayeredDigraphEmbedding", "Orientation" -> Left}]
```

The tensor network graph is a graph annotated with tensors and contraction indices.

```wl
TensorNetworkQ[tn] && GraphQ[net] && TensorNetworkGraphQ[net]
```

For a graph to be a tensor network graph, two main conditions must be met, which is what [TensorNetworkGraphQ]() checks. First, every vertex in the graph must have properly formatted indices consisting only of Subscript or Superscript expressions, and each vertex cannot contain any duplicate indices - all indices at any single vertex must be unique from each other.

Second, the tensor rank compatibility condition must be satisfied. This can happen in two ways: either each vertex's tensor rank must exactly match the number of indices assigned to that vertex, and when counting all index occurrences throughout the entire graph, every distinct index must appear exactly twice across all vertices (ensuring proper pairing for tensor contraction), or alternatively, all tensors in the network must have rank zero representing scalar tensors with no indices.

Lists all annotation keys available for the tensor network graph:

```wl
AnnotationKeys[{net, 0}]
```

Let’s look at tensor, vertex labels, and corresponding indexes in the tensor network graph:

```wl
list = Developer`FromPackedArray@VertexList[net];
TableForm[
 Transpose[
  Prepend[AnnotationValue[{net, list}, #] & /@ {"Tensor", "Index"}, 
   Sort@AnnotationValue[net, VertexLabels]]], TableDepth -> 2, 
 TableHeadings -> {None, (Style[#1, 
       Bold] &) /@ {"Vertex index ->\n Vertex label", "Tensor", 
     "Leg indices"}}]
```

Tensors in the tensor network are mixed type, meaning they consist of so-called “contravariant” (upper) indices and “covariant” (lower) indices. For example, the 2nd measurement (7th vertex), acts on qubit-2 (denoted by contravariant and covariant indices 2) and its result is saved on wire, denoted by the index “-1”.

Vertices correspond to circuit’s operators/gate indices, in addition to initial-state tensors with non-positive indices:

```wl
verts = VertexList[net]
```

```wl
nOps = Length@circuit["Flatten"]["Operators"]
```

```wl
nOps == Max[verts]
```

Note that each edge represents (i.e., is tagged by) a contraction:

```wl
EdgeList[net]
```

Corresponding contraction:

```wl
EdgeTags[net]
```

Perform the contraction:

```wl
finalTensor = TensorNetworkContract[net]
```

Confirm that the result is the same as default circuit application:

```wl
circuit[]["Tensor"] == finalTensor
```

Another tensor network representation uses indices as graph vertices with tensors as cliques:

```wl
indexNet = 
 TensorNetworkIndexGraph[net, 
  GraphLayout -> {"LayeredDigraphEmbedding", "Orientation" -> Left}]
```

In the above graph, the directed edges imply tensor contraction; also tensors are cliques in above graph:

```wl
HighlightGraph[indexNet, 
 Subgraph[indexNet, #] & /@ FindClique[indexNet, Infinity, All]]
```

Free indices are the ones that are left after contraction:

```wl
TensorNetworkFreeIndices[net]
```

Highlight free indices:

```wl
HighlightGraph[indexNet, TensorNetworkFreeIndices[net]]
```

Free indices can be extracted as vertices with zero in- and out-degree:

```wl
freeVertices = Pick[VertexList[indexNet], 
 VertexInDegree[indexNet] + VertexOutDegree[indexNet], 0]
```

```wl
ContainsExactly[TensorNetworkFreeIndices[net], freeVertices]
```

### Contraction and Einstein Summation

Useful information about a tensor network graph can be extracted using [TensorNetworkGraphData]():

```wl
TensorNetworkGraphData[net] // Dataset
```

Also, one can extract the same data directly using graph annotations:

```wl
indices = 
 AnnotationValue[{net, list}, "Index"] /. Rule @@@ EdgeTags[net];
out = TensorNetworkFreeIndices[net];
tensors = AnnotationValue[{net, list}, "Tensor"];
```

Show [TensorNetworkContract]() matches [EinsteinSummation]():

```wl
TensorNetworkContract[net] == 
 Activate@EinsteinSummation[indices -> out, tensors]
```

One can compare contraction path strategies for the network:

Perform the contraction with a greedy contraction path:

```wl
TensorNetworkContract[net, "Greedy"]; // RepeatedTiming
```

Optimize the contraction order with an optimal contraction path:

```wl
TensorNetworkContract[net, "Optimal"]; // RepeatedTiming
```

### Initial state different from ground state

Note that the initial tensors in the tensor network we studied here were the computational $|0\rangle$ register states. Additionally, one can start from any initial state.

Generate a random state:

```wl
\[Psi]0 = QuantumState["RandomPure"[3]];
```

Initialize the tensor network from above state:

```wl
net2 = QuantumCircuitOperator[{\[Psi]0, circuit}]["TensorNetwork"];
```

Show the tensor contraction is the same as transformation of state by the circuit:

```wl
TensorNetworkContract[net2] == circuit[\[Psi]0]["Tensor"]
```

## Supplement info

### ToTensorNetworkGraph

Any directed graph can be turned into a tensor network graph, even if the graph is not annotated.

```wl
SeedRandom[1];
graph = DirectedGraph[RandomGraph[{10, 10}], "Acyclic", 
  VertexLabels -> v_ :> HoldForm[v]]
```

Convert the graph into a tensor network graph with symbolic tensors whose rank matches each vertex's degree:

```wl
qcTN = ToTensorNetworkGraph[graph]
```

Get the tensor network graph data:

```wl
TensorNetworkGraphData@qcTN
```

One can also generate a numeric random tensor network with fixed bond dimension 2 from the same graph:

```wl
qcTNNumeric = RandomTensorNetwork[graph, {2}];
TensorNetworkData@qcTNNumeric
```

### Package-scoped symbols

In the Wolfram quantum framework, there are some package-scoped symbols that live in the `` Wolfram`QuantumFramework`PackageScope` `` context.

```wl
?Wolfram`QuantumFramework`PackageScope`$*
```
