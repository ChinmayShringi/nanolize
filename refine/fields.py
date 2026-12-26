"""Socket-safe helpers used only for the added Cycles volume fields."""
import bpy


class Field:
    def __init__(self,mat):
        self.tree=mat.node_tree
        self.n=self.tree.nodes
        self.count=0

    def set(self,socket,source):
        if isinstance(source,bpy.types.NodeSocket):
            self.tree.links.new(source,socket)
        else:
            socket.default_value=source

    def node(self,kind,label=''):
        ob=self.n.new('ShaderNode'+kind)
        ob.label=label
        ob.location=(-1480+200*(self.count%8),-3000-280*(self.count//8))
        self.count+=1
        return ob

    @staticmethod
    def src(socket):
        if socket.is_linked:
            return socket.links[0].from_socket
        return socket.default_value

    def math(self,op,*values):
        node=self.node('Math')
        node.operation=op
        for s,v in zip(node.inputs,values):
            self.set(s,v)
        return node.outputs[0]

    def mul(self,a,b):
        return self.math('MULTIPLY',a,b)

    def add(self,a,b):
        return self.math('ADD',a,b)

    def mad(self,a,b,c):
        return self.math('MULTIPLY_ADD',a,b,c)

    def remap(self,v,x,y,low,high,label=''):
        n=self.node('MapRange',label)
        n.interpolation_type='SMOOTHSTEP'
        n.clamp=True
        for a,b in zip(n.inputs,(v,x,y,low,high)):self.set(a,b)
        return n.outputs[0]

    def vec(self,x,y,z):
        n=self.node('CombineXYZ')
        for a,b in zip(n.inputs,(x,y,z)):self.set(a,b)
        return n.outputs[0]

    def noise(self,coord,detail=2.5):
        n=self.node('TexNoise','Advected mixing')
        self.set(n.inputs['Vector'],coord)
        n.inputs['Scale'].default_value=1.
        n.inputs['Detail'].default_value=detail
        n.inputs['Roughness'].default_value=.565
        return n.outputs['Fac']

    def rgb(self,a,b,t,op='MIX'):
        mix=self.node('MixRGB')
        mix.blend_type=op
        for s,v in zip(mix.inputs,(t,a,b)):self.set(s,v)
        return mix.outputs[0]

    def tint(self,target,rgb,factor=1.):
        self.set(target,self.rgb(self.src(target),(*rgb,1.),factor,'MULTIPLY'))

    def gain(self,target,v):
        self.set(target,self.mul(self.src(target),v))

    def by_label(self,label):
        return next(n for n in self.n if n.label==label)

    def envelope(self,name,pairs):
        n=self.node('Value',name)
        value=n.outputs[0]
        for f,x in pairs:
            value.default_value=x
            value.keyframe_insert('default_value',frame=f)
        return value
