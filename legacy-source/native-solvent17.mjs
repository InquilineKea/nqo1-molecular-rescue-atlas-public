export function withNativeSolvent(scene,record){
 if(!record||scene.time_ps!==record.time_ps)throw Error('Native solvent frame identity mismatch');
 const water={name:'Native water shell · FAD 6 Å',atoms:[],bonds:[],role:'solvent'};
 record.hydrogenatedWaters.forEach((w,i)=>{const n=water.atoms.length;w[2].forEach((p,j)=>water.atoms.push([...p,j===0?'O':'H',(j===0?'O':j===1?'A':'B')+(i+1)]));water.bonds.push([n,n+1,1],[n,n+2,1])});
 const ion=record.ionShell.map((v,i)=>({name:'Native '+v[1]+' ion '+(i+1),atoms:[[...v[3],v[1]==='NA'?'Na':'Cl']],bonds:[],role:'solvent-ion'}));
 return {...scene,ligands:[...scene.ligands,water,...ion],nativeSolvent:{source:record.driveFile,waterCount:record.hydrogenatedWaters.length,proteinShellWaterCount:record.proteinShellWaterCount,ionCount:record.ionShell.length,cutoffFad_A:6,cutoffProtein_A:3.5}};
}
